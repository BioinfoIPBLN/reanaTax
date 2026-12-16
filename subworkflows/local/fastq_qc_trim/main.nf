//
// Read QC before and after adapter/quality trimming: fastp for short reads,
// fastplong for long ones (--long_reads).
//

include { FASTQC as FASTQC_RAW  } from '../../../modules/nf-core/fastqc/main'
include { FASTQC as FASTQC_TRIM } from '../../../modules/nf-core/fastqc/main'
include { FASTP                 } from '../../../modules/nf-core/fastp/main'
include { FASTPLONG             } from '../../../modules/local/fastplong/main'
include { trimmedReadCounts     } from '../utils_nfcore_reanatax_pipeline'

workflow FASTQ_QC_TRIM {

    take:
    ch_reads // channel: [ val(meta), [ path(fastq) ] ]
    adapter_fasta // path(fasta) or [] - a plain value, not a channel
    skip_fastqc // boolean
    skip_trimming // boolean
    save_trimmed_fail // boolean
    long_reads // boolean: trim with fastplong instead of fastp

    main:

    def ch_multiqc_files = channel.empty()
    def ch_raw_qc = channel.empty()

    if (!skip_fastqc) {
        FASTQC_RAW(ch_reads)
        ch_raw_qc = FASTQC_RAW.out.zip
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC_RAW.out.zip.map { _meta, zip -> zip })
    }

    def ch_trimmed = ch_reads
    def ch_fastp_json = channel.empty()

    if (!skip_trimming && long_reads) {
        FASTPLONG(
            ch_reads.map { meta, reads -> [meta, reads, adapter_fasta ?: []] },
            save_trimmed_fail,
        )
        ch_fastp_json = FASTPLONG.out.json
        ch_multiqc_files = ch_multiqc_files.mix(FASTPLONG.out.json.map { _meta, json -> json })
        ch_trimmed = FASTPLONG.out.reads.map { meta, reads -> [meta, reads instanceof List ? reads : [reads]] }
    }
    else if (!skip_trimming) {
        FASTP(
            ch_reads.map { meta, reads -> [meta, reads, adapter_fasta ?: []] },
            false,
            save_trimmed_fail,
            false,
        )
        ch_fastp_json = FASTP.out.json
        ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.json.map { _meta, json -> json })

        // fastp emits a single-element list for single-end input; normalise so
        // downstream processes always see a list.
        ch_trimmed = FASTP.out.reads.map { meta, reads -> [meta, reads instanceof List ? reads : [reads]] }
    }

    //
    // A library that trimming emptied goes on as an empty library, and is named.
    //
    // fastp exits 0 when it keeps no reads at all, so nothing else stops the
    // run. That is right for a blank control that was all adapter dimers, and
    // wrong for a deep library cut by a setting that does not fit it; the
    // warning is where the two are told apart. FastQC is not run on it: fastp
    // writes an empty library as one empty gzip member per output chunk, and
    // FastQC reads each member by recursion: on PRJNA503437 (265,938 empty
    // members in the first 6 MB) it overflowed its stack and hid the real
    // cause behind a Java stack trace.
    //
    if (!skip_trimming && !skip_fastqc) {
        def ch_trimmed_nonempty = ch_trimmed
            .join(ch_fastp_json)
            .filter { meta, _reads, json ->
                def counts = trimmedReadCounts(json)
                if (counts.after == 0) {
                    def why = counts.removed.collect { reason, count -> "${reason.replace('_', ' ')}: ${count}" }.join(', ')
                    log.warn("Trimming kept none of the ${counts.before} reads of '${meta.id}'${why ? " (${why})" : ''}. It goes on as an empty library and FastQC is not run on it. If it is not a blank, check --fastp_args against its read lengths.")
                }
                counts.after != 0
            }
            .map { meta, reads, _json -> [meta, reads] }
        FASTQC_TRIM(ch_trimmed_nonempty)
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC_TRIM.out.zip.map { _meta, zip -> zip })
    }

    //
    // "Nothing here will read the raw FASTQ again."
    //
    // Emitted as the OUTPUTS of the tasks that had to finish first rather than
    // as a flag, so a consumer can make the deletion wait on them by data
    // dependency. It is deliberately empty when trimming is skipped: the raw
    // reads are then the working read set, and everything downstream is still
    // holding them.
    def ch_raw_finished = channel.empty()
    if (!skip_trimming) {
        ch_raw_finished = skip_fastqc
            ? ch_trimmed.map { meta, reads -> [meta, reads] }
            : ch_trimmed.join(ch_raw_qc).map { meta, reads, zip -> [meta, [reads, zip].flatten()] }
    }

    emit:
    reads = ch_trimmed // channel: [ val(meta), [ path(fastq) ] ]
    raw_finished = ch_raw_finished // channel: [ val(meta), [ path(sentinel) ] ] - see above
    fastp_json = ch_fastp_json // channel: [ val(meta), path(json) ]
    multiqc_files = ch_multiqc_files // channel: path(file)
}
