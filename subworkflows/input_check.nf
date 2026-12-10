// Read and validate the samplesheet.
//
// Expected columns: sample, fastq_1, fastq_2 and, optionally, truth_vcf.
// Relative paths are resolved against the folder that holds the samplesheet,
// so a samplesheet and its data can be moved together.

def resolvePath(String value, samplesheetDir) {
    if (value ==~ /^[a-zA-Z][a-zA-Z0-9+.-]*:\/\/.*/ || value.startsWith('/')) {
        return file(value, checkIfExists: true)
    }
    return file(samplesheetDir.resolve(value).normalize().toString(), checkIfExists: true)
}

def parseRow(Map row, samplesheetDir, int lineNumber) {
    def sample = row.sample?.trim()
    if (!sample) {
        error "Samplesheet line ${lineNumber}: the 'sample' column is empty"
    }
    if (!(sample ==~ /^[A-Za-z0-9._-]+$/)) {
        error "Samplesheet line ${lineNumber}: sample name '${sample}' may only contain letters, numbers, '.', '_' and '-'"
    }
    ['fastq_1', 'fastq_2'].each { col ->
        if (!row[col]?.trim()) {
            error "Samplesheet line ${lineNumber}: the '${col}' column is empty for sample '${sample}'"
        }
    }
    def meta  = [id: sample]
    def reads = [resolvePath(row.fastq_1.trim(), samplesheetDir), resolvePath(row.fastq_2.trim(), samplesheetDir)]
    def truth = row.truth_vcf?.trim() ? resolvePath(row.truth_vcf.trim(), samplesheetDir) : null
    return [meta, reads, truth]
}

workflow INPUT_CHECK {
    take:
    samplesheet   // path to the samplesheet CSV

    main:
    def sheet = file(samplesheet, checkIfExists: true)
    def sheetDir = sheet.parent
    def header = sheet.readLines()[0].split(',')*.trim()
    def missing = ['sample', 'fastq_1', 'fastq_2'] - header
    if (missing) {
        error "Samplesheet ${sheet.name} is missing required column(s): ${missing.join(', ')}"
    }

    rows = channel
        .fromPath(sheet)
        .splitCsv(header: true, strip: true)
        .toList()
        .flatMap { list ->
            def ids = list*.sample
            def dups = ids.findAll { id -> ids.count(id) > 1 }.unique()
            if (dups) {
                error "Samplesheet has duplicated sample names: ${dups.join(', ')}"
            }
            list.withIndex().collect { row, i -> parseRow(row, sheetDir, i + 2) }
        }

    reads = rows.map { meta, fastqs, _truth -> [meta, fastqs] }
    truth = rows.filter { _meta, _fastqs, truth -> truth != null }.map { meta, _fastqs, truth -> [meta, truth] }

    emit:
    reads   // [ meta, [ fastq_1, fastq_2 ] ]
    truth   // [ meta, truth_vcf ], only samples with a truth set
}
