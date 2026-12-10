process REPORT {
    tag "$root"
    label 'small'
    conda "${projectDir}/envs/report.yml"
    publishDir "${params.outdir}", mode: params.publish_mode, overwrite: false

    input:
    tuple val(root), path(checkm2_report), path(derep_dir),
        path(busco_summary, stageAs: 'busco_summary/*'),
        path(gtdbtk_summary, stageAs: 'gtdbtk_summary/*'),
        path(gvclass_summary, stageAs: 'gvclass_summary/*'),
        path(ssu_bin_summaries, stageAs: 'ssu_summary/*')

    output:
    path "${root}_bin_report.xlsx", emit: report

    script:
    """
    #!/usr/bin/env python3
    import pandas as pd
    import glob, os

    def is_placeholder(p):
        return os.path.basename(str(p)) == "NO_FILE"

    bin_fastas = sorted(
        glob.glob(os.path.join("${derep_dir}", "*.fa")) +
        glob.glob(os.path.join("${derep_dir}", "*.fasta"))
    )
    df = pd.DataFrame({"Bin": [os.path.splitext(os.path.basename(fasta))[0] for fasta in bin_fastas]})
    quality = pd.read_csv("${checkm2_report}", sep="\\t").rename(columns={"Name": "Bin"})
    df = df.merge(quality, on="Bin", how="left", validate="one_to_one")

    def safe_read(path, label):
        if is_placeholder(path):
            print(f"[REPORT] {label} not run for this sample - leaving those columns as N/A")
            return None
        matches = glob.glob(str(path))
        if not matches:
            print(f"[REPORT] no {label} file found at {path} - leaving those columns as N/A")
            return None
        return pd.read_csv(matches[0] if os.path.isdir(path) else path, sep="\\t")

    gtdb = safe_read("${gtdbtk_summary}", "GTDB-Tk summary")
    if gtdb is not None:
        gtdb_cols = gtdb[["user_genome", "classification", "closest_genome_reference",
                           "closest_genome_ani", "closest_genome_af", "red_value"]]
        gtdb_cols = gtdb_cols.rename(columns={"user_genome": "Bin", "classification": "GTDB_classification"})
        df = df.merge(gtdb_cols, on="Bin", how="left")
    else:
        for c in ["GTDB_classification", "closest_genome_reference", "closest_genome_ani", "closest_genome_af", "red_value"]:
            df[c] = "N/A"

    busco = safe_read("${busco_summary}", "BUSCO summary")
    if busco is not None:
        busco.columns = [c.strip() for c in busco.columns]
    
        # Column names are matched flexibly rather than hardcoded exactly, since
        # this file's literal header wasn't independently confirmed the way the
        # other three tools' were - verify against your real file (see note below)
        # and tell me if any of these end up matching the wrong column.
        def find_col(candidates):
            for cand in candidates:
                for c in busco.columns:
                    if c.lower().replace(" ", "_") == cand:
                        return c
            return None
    
        input_col      = find_col(["input_file", "input"])
        complete_col   = find_col(["complete"])
        single_col     = find_col(["single", "complete_single", "complete_sc"])
        dup_col        = find_col(["duplicated", "complete_duplicated"])
        frag_col       = find_col(["fragmented"])
        missing_col    = find_col(["missing"])
        nmarkers_col   = find_col(["n_markers", "total_buscos"])
    
        busco["Bin"] = busco[input_col].apply(lambda f: os.path.splitext(os.path.basename(str(f)))[0])
    
        rename_map = {"Bin": "Bin"}
        keep_cols = ["Bin"]
        for col, label in [
            (complete_col,  "BUSCO_Complete"),
            (single_col,    "BUSCO_Complete_Single"),
            (dup_col,       "BUSCO_Complete_Duplicated"),
            (frag_col,      "BUSCO_Fragmented"),
            (missing_col,  "BUSCO_Missing"),
            (nmarkers_col, "BUSCO_n_markers"),
        ]:
            if col is not None:
                rename_map[col] = label
                keep_cols.append(col)
    
        busco_cols = busco[keep_cols].rename(columns=rename_map)
        df = df.merge(busco_cols, on="Bin", how="left")
    else:
        for c in ["BUSCO_Complete", "BUSCO_Complete_Single", "BUSCO_Complete_Duplicated",
                  "BUSCO_Fragmented", "BUSCO_Missing", "BUSCO_n_markers"]:
            df[c] = "N/A"

    gv = safe_read("${gvclass_summary}", "GVClass summary")
    if gv is not None:
        gv_cols = gv[["query", "taxonomy_majority"]].rename(
            columns={"query": "Bin", "taxonomy_majority": "GVclass_classification"})
        df = df.merge(gv_cols, on="Bin", how="left")
    else:
        df["GVclass_classification"] = "N/A"
    
    df["ssuextract_tax"] = "N/A"
    df["ssuextract_tax_reference"] = "N/A"
    df["SSU_seq"] = "N/A"
    # Summary filenames retain the canonical bin ID from before dereplication.
    for summary in glob.glob("ssu_summary/*.report.tsv"):
        bin_id = os.path.basename(summary)[:-len(".report.tsv")]
        representative = df["Bin"] == bin_id
        if not representative.any() or os.path.getsize(summary) == 0:
            continue
        ssu_hits = safe_read(summary, "SSU screening summary")
        if len(ssu_hits) > 0:
            # Keep the existing workbook behavior of reporting the last hit.
            last_hit = ssu_hits.iloc[-1]
            df.loc[representative, "ssuextract_tax"] = last_hit.get("taxonomy", "N/A")
            df.loc[representative, "ssuextract_tax_reference"] = last_hit.get("reference_taxonomy", "N/A")
            df.loc[representative, "SSU_seq"] = last_hit.get("query_sequence", "N/A")

    df.insert(0, "Sample", "${root}")
    df.to_excel("${root}_bin_report.xlsx", index=False)
    """

    stub:
    """
    touch "${root}_bin_report.xlsx"
    """
}
