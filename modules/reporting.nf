process PREFLIGHT_R_REPORTING {
    tag 'R-renv-PNG'
    label 'r_plotting'
    errorStrategy 'finish'
    cache false

    input:
    path r_lock

    output:
    path 'r_reporting_ready.txt', emit: ready

    shell:
    '''
    Rscript --vanilla "!{projectDir}/bin/check_reporting_runtime.R" \
      --project "!{projectDir}" --session-output r_reporting_ready.txt
    '''
}


process MULTIQC_COHORT {
    tag 'cohort-read-qc'
    label 'reporting'
    container params.multiqc_image
    errorStrategy 'finish'

    publishDir "${params.outdir}/cohort/current/technical_qc", mode: 'copy', overwrite: true

    input:
    path fastqc_reports, stageAs: 'fastqc??/*'

    output:
    path 'multiqc_report.html', emit: report
    path 'multiqc_data', emit: data

    shell:
    '''
    set -euo pipefail
    if ! find -L . -type f -name '*_fastqc.zip' -print -quit | grep -q .; then
      mkdir multiqc_data
      printf '<!doctype html><html><body><h1>AMREvoFlow MultiQC</h1><p>No FastQC reports were produced in this run.</p></body></html>\n' \
        > multiqc_report.html
      printf 'No FastQC reports were produced.\n' > multiqc_data/README.txt
      exit 0
    fi
    multiqc . --module fastqc --force --filename multiqc_report.html --outdir multiqc_output
    mv multiqc_output/multiqc_report.html .
    multiqc_data_dir="$(find multiqc_output -mindepth 1 -maxdepth 1 \
      -type d -name '*_data' -print -quit)"
    test -n "${multiqc_data_dir}"
    mv "${multiqc_data_dir}" multiqc_data
    '''
}


process BUILD_REPORTS {
    tag "${run_id}"
    label 'reporting'
    errorStrategy 'finish'

    input:
    path resolved_files, stageAs: 'resolved??/*'
    path artifacts, stageAs: 'artifact??/*'
    val results_root
    val run_id
    val configuration_b64

    output:
    path 'report.done', emit: done
    path 'run_summary.txt', emit: summary
    path 'sample_status.tsv', emit: status
    path 'software_versions.tsv', emit: versions

    shell:
    '''
    set -euo pipefail
    resolved_args=()
    for resolved in resolved??/*; do
      resolved_args+=(--resolved "$resolved")
    done
    build_reports.py \
      "${resolved_args[@]}" \
      --artifact-dir . \
      --results-root "!{results_root}" \
      --output-dir "!{results_root}/cohort/current" \
      --snapshot-dir "!{results_root}/cohort/snapshots/!{run_id}" \
      --run-id "!{run_id}" \
      --configuration-base64 '!{configuration_b64}'
    cp "!{results_root}/cohort/current/run_summary.txt" run_summary.txt
    cp "!{results_root}/cohort/current/sample_status.tsv" sample_status.tsv
    cp "!{results_root}/cohort/current/software_versions.tsv" software_versions.tsv
    touch report.done
    '''
}


process PLOT_COHORT {
    tag "${run_id}"
    label 'r_plotting'
    errorStrategy 'finish'

    publishDir { "${results_root}/cohort/current" },
        mode: 'copy', overwrite: true, pattern: 'plots'
    publishDir { "${results_root}/cohort/snapshots/${run_id}" },
        mode: 'copy', overwrite: true, pattern: 'plots'
    publishDir { "${results_root}/cohort/current" },
        mode: 'copy', overwrite: true, pattern: 'software_versions.tsv'
    publishDir { "${results_root}/cohort/snapshots/${run_id}" },
        mode: 'copy', overwrite: true, pattern: 'software_versions.tsv'
    publishDir { "${results_root}/cohort/current/provenance" },
        mode: 'copy', overwrite: true, pattern: 'r_reporting_session.txt'
    publishDir { "${results_root}/cohort/snapshots/${run_id}/provenance" },
        mode: 'copy', overwrite: true, pattern: 'r_reporting_session.txt'

    input:
    path sample_status, stageAs: 'tables/sample_status.tsv'
    path software_versions, stageAs: 'tables/software_versions.tsv'
    path r_lock
    val results_root
    val run_id

    output:
    path 'plots', emit: plots
    path 'software_versions.tsv', emit: versions
    path 'r_reporting_session.txt', emit: session

    shell:
    '''
    Rscript --vanilla "!{projectDir}/bin/plot_cohort.R" \
      --project "!{projectDir}" --status "!{sample_status}" \
      --versions "!{software_versions}" --versions-output software_versions.tsv \
      --output-dir plots --session-output r_reporting_session.txt \
      --ont-min-bases "!{params.ont_min_bases}" \
      --ont-min-n50 "!{params.ont_min_n50}" \
      --ont-min-mean-q "!{params.ont_min_mean_q}" \
      --assembly-min-completeness "!{params.assembly_min_completeness}" \
      --assembly-pass-completeness "!{params.assembly_pass_completeness}" \
      --assembly-pass-contamination "!{params.assembly_pass_contamination}" \
      --assembly-max-contamination "!{params.assembly_max_contamination}"
    '''
}
