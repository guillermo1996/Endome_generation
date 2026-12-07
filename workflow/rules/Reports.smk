################################################################################
## Reports: rendered reports of the pipeline outputs
################################################################################

from types import SimpleNamespace

## Variables
################################################################################
### Axes of the report targets
endome_axes_pseudobulk = table_axes("dataset", "group", "endome_name", "pseudobulk_method")
endome_axes_dtu = table_axes("dataset", "group", "endome_name", "pseudobulk_method", "saturn_method")

### Transcriptomes (prefix) with ORFs: one validation and one information content report each
endome_axes_info = table_axes("dataset", "group", "prefix", where = "has_orfs")

### ENDomes (prefix x orf_filter x width x txEnd) with ORFs: one DuckDB with its information scores each
endome_axes_scores = table_axes("dataset", "prefix", "orf_filter", "width", "txEnd", where = "has_orfs")

### Transcriptomes with a step 02 assembly (pre-truncated GTFs have none)
endome_axes_isopedia = table_axes("dataset", "group", "merge_method", where = "has_orfs")

### Bin information scoring settings.
scoring_settings = config.get("scoring_settings", {}).get("default")

## Input functions
################################################################################
### `template` filled in for every ENDome (orf_filter x width x txEnd) of the prefix wildcard
def prefix_endomes(template):
    def _input(wildcards):
        rows = endome_table.loc[endome_table["has_orfs"] & (endome_table["prefix"] == wildcards.prefix), ["orf_filter", "width", "txEnd"]].drop_duplicates()
        if rows.empty:
            raise ValueError(f"'{wildcards.prefix}' has no ENDome with ORFs in pipeline_runs (pre-truncated GTFs have no reports)")
        n = len(rows)
        return expand(template, zip, dataset = [wildcards.dataset] * n,
                      prefix = [wildcards.prefix] * n, **rows.to_dict("list"))
    return _input

### `template` filled in for every ORF filter of the prefix wildcard
def prefix_orf_filters(template):
    def _input(wildcards):
        filters = endome_table.loc[endome_table["has_orfs"] & (endome_table["prefix"] == wildcards.prefix), "orf_filter"].drop_duplicates().tolist()
        return expand(template, dataset = wildcards.dataset, prefix = wildcards.prefix, orf_filter = filters)
    return _input

### Step 02 wildcards (dataset, group, merge_method) of the prefix wildcard
def prefix_parts(wildcards):
    return dict(zip(["dataset", "group", "merge_method"], wildcards.prefix.split(".")))

### GTF of the assembly merge (input of manual_filter) of the prefix wildcard
def prefix_merge_gtf(wildcards):
    parts = prefix_parts(wildcards)
    return expand(get_filter_input(SimpleNamespace(**parts)), **parts)

## ENDome reports (step 05): one per transcriptome, comparing its ENDomes
################################################################################
### R05a - ENDome validation: from the assembly merge to the truncated windows
rule endome_validation_report:
    message: "--- Rendering the ENDome validation report - {wildcards.prefix} ---"
    input:
        input_gtf = prefix_merge_gtf,
        assembly_gtf = lambda wc: expand(rules.manual_filter.output.gtf, **prefix_parts(wc)),
        ref_gtf = ref_annotation,
        pigeon_classification = rules.pigeon_classify.output.classification_txt,
        pigeon_kept = branch(lambda wc: not get_input_setting(wc.prefix, "skip_pigeon_filter"),
            then = rules.pigeon_filter.output.pigeon_summary),
        isoform_summary = rules.ORF_categorization.output.isoform_summary,
        orf_filter_gtf = prefix_orf_filters(rules.ORF_filtration.output.gtf_filter),
        merge_table = prefix_endomes(rules.txendcutr_truncation.output.merge_table),
        overlap_table = prefix_endomes(rules.txendcutr_truncation.output.transcript_overlap),
        endome_gtf = prefix_endomes(rules.txendcutr_truncation.output.gtf),
        tss_evidence = rules.download_isomatch_guide.output.tss,
        tes_evidence = rules.download_isomatch_guide.output.tes,
        isopedia_transcripts = lambda wc: expand(rules.isopedia_summary.output.transcripts, **prefix_parts(wc)),
        isopedia_samples = lambda wc: expand(rules.isopedia_summary.output.samples, **prefix_parts(wc))
    output:
        html = step05.path("reports/{prefix}.validation_report.html")
    log: step05.logs("reports/{prefix}.validation_report.log")
    benchmark: step05.benchmark("reports/{prefix}.validation_report.tsv")
    params:
        merge_method = lambda wc: prefix_parts(wc)["merge_method"],
        merge_settings = lambda wc: merge_settings.get(prefix_parts(wc)["merge_method"], {}),
        end_tolerance = config.get("end_tolerance", 50),
        skip_pigeon_filter = lambda wc: bool(get_input_setting(wc.prefix, "skip_pigeon_filter")),
        orf_filter_settings = orf_filter_settings,
        isopedia_settings = isopedia_settings,
        isopedia_version = isopedia_version,
        isopedia_index = isopedia_index_dir
    resources:
        mem_mb = 16000
    conda: "../envs/r.yaml"
    script: "../reports/R05a-ENDome_Validation_Report.Rmd"

### R05b - Information content: bins, merges and information scores of the ENDomes
rule endome_info_report:
    message: "--- Rendering the information content report - {wildcards.prefix} ---"
    input:
        duckdb = prefix_endomes(rules.endome_build_db.output.duckdb),
        done = prefix_endomes(rules.endome_compute_scores.output.done)
    output:
        html = step05.path("reports/{prefix}.info_report.html")
    log: step05.logs("reports/{prefix}.info_report.log")
    benchmark: step05.benchmark("reports/{prefix}.info_report.tsv")
    params:
        merge_distance = txendcutr_settings["merge_distance"],
        protein_metric = scoring_settings["protein_metric"],
        length_scaling = scoring_settings["length_scaling"],
        member_weights = scoring_settings["member_weights"],
        component_weights = scoring_settings["component_weights"],
        mmseqs2_settings = mmseq2_settings
    conda: "../envs/r.yaml"
    script: "../reports/R05b-Information_Content_Report.Rmd"

## UTR usage reports (step 07)
################################################################################
### Disabled until R07a/R07b are updated (old versions in workflow/old_reports/)
# rule pseudobulk_report:
#     message: "--- Rendering the pseudobulk report of {wildcards.endome_name} ---"
#     input:
#         cells = expand(rules.process_scUTRquant.output.cells, pseudobulk_method = config.get("pseudobulk_preset", ["default"]), allow_missing = True),
#         pseudobulk = expand(rules.pseudobulk_scUTRquant.output.pseudobulk, pseudobulk_method = config.get("pseudobulk_preset", ["default"]), allow_missing = True),
#         covariates = sc_dataset["sample_table"],
#     output:
#         html = step07.path("reports/{endome_name}.pseudobulk_report.html")
#     log: step07.logs("reports/{endome_name}.pseudobulk_report.log")
#     benchmark: step07.benchmark("reports/{endome_name}.pseudobulk_report.tsv")
#     params:
#         preset_settings = pseudobulk_settings,
#         satuRn = {**satuRn_settings["default"], **sc_dataset},
#     conda: "../envs/r.yaml"
#     script: "../reports/R07a-Pseudobulk_Report.Rmd"

# rule satuRn_report:
#     message: "--- Rendering the satuRn report of {wildcards.endome_name} ---"
#     input:
#         results = expand(rules.satuRn_DTU.output.results_rds,
#             pseudobulk_method = config.get("pseudobulk_preset", ["default"]),
#             saturn_method = config.get("satuRn_preset", ["default"]), allow_missing = True),
#         diagnostics = expand(rules.satuRn_DTU.output.diagnostics_rds,
#             pseudobulk_method = config.get("pseudobulk_preset", ["default"]),
#             saturn_method = config.get("satuRn_preset", ["default"]), allow_missing = True),
#         pseudobulk = expand(rules.pseudobulk_scUTRquant.output.pseudobulk,
#             pseudobulk_method = config.get("pseudobulk_preset", ["default"]), allow_missing = True),
#         n_cells = expand(rules.pseudobulk_scUTRquant.output.n_cells,
#             pseudobulk_method = config.get("pseudobulk_preset", ["default"]), allow_missing = True),
#         sample_table = sc_dataset["sample_table"],
#     output:
#         html = step07.path("reports/{endome_name}.satuRn_report.html")
#     log: step07.logs("reports/{endome_name}.satuRn_report.log")
#     benchmark: step07.benchmark("reports/{endome_name}.satuRn_report.tsv")
#     params:
#         pseudobulk_settings = pseudobulk_settings,
#         satuRn_settings = satuRn_settings,
#         comparison = {key: sc_dataset.get(key) for key in ["stratify_by", "celltypes", "contrasts", "covariates", "exclude_samples"]},
#         genes_of_interest = ["APP", "SNCA"],
#         top_genes = 6,
#     conda: "../envs/r.yaml"
#     script: "../reports/R07b-satuRn_Report.Rmd"

## Targets
################################################################################
rule isopedia:
    input:
        transcripts = expand(rules.isopedia_summary.output.transcripts, zip, **endome_axes_isopedia)

rule info_score:
    input:
        done = expand(rules.endome_compute_scores.output.done, zip, **endome_axes_scores)

rule validation_report:
    input:
        html = expand(rules.endome_validation_report.output.html, zip, **endome_axes_info)

rule info_report:
    input:
        html = expand(rules.endome_info_report.output.html, zip, **endome_axes_info)

rule pseudobulk:
    input:
        pseudobulk = expand(rules.pseudobulk_scUTRquant.output.pseudobulk, zip, **endome_axes_pseudobulk)
        # report = expand(rules.pseudobulk_report.output.html, zip, **endome_axes_sce)

rule satuRn:
    input:
        results = expand(rules.satuRn_DTU.output.results, zip, **endome_axes_dtu)
        # report = expand(rules.satuRn_report.output.html, zip, **endome_axes_sce)
