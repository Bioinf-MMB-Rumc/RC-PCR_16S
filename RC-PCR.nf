#!/usr/bin/env nextflow
params.threads = 4
params.outDir = "/workflow/output"
params.reads = "$baseDir/test/test_OUT01_R{1,2}.fastq.gz"
params.UMILEN = 25
params.minreadlength = 75
params.database = "SILVA"
params.refseq = "refseq_k31"
params.abricate = true
params.mindepth = 1
params.minfragments = 100
params.minamps = 3
params.minabundance = 0.01
params.mincoverage = 30.0
params.samplename = "16S_bacterium"

// Parsing the input parameters
outDir           = "$params.outDir"
threads          = "$params.threads"
UMILEN           = "$params.UMILEN"
minreadlength    = "$params.minreadlength"
database         = "$params.database"
refseq           = "$params.refseq"
primerfile       = "${baseDir}/db/${database}/primers/${database}_primers.fasta"
ptrimfile        = "${baseDir}/db/${database}/primers/amplicons_16S.txt"
bedfile          = "${baseDir}/db/${database}/primers/${database}_primers.bed"
KMAdb            = "${baseDir}/db/${database}/KMA/${database}"
refseqdb         = "${baseDir}/db/${refseq}/KMA/${refseq}"
blastdbpath      = "${baseDir}/db/${database}/"
samplename       = "$params.samplename"
abricate         = "$params.abricate"
min_depth        = "$params.mindepth"
min_fragments    = "$params.minfragments"
min_amplicons    = "$params.minamps"
min_abundance    = "$params.minabundance"
min_coverage     = "$params.mincoverage"

// Tools paths and command prefixes
reporter         = "$baseDir/scripts/final_report.py"
vcf2table        = "$baseDir/scripts/vcf2table.py"

// Parsing the input parameters
outDir           = "$params.outDir"+"/${samplename}"
threads          = "$params.threads"

// special channel for the fastQ reads
Channel
      .fromFilePairs( params.reads )
      .ifEmpty { "cannot find read pairs in path"}
      .into  { reads_ch1; reads_ch2 }

log.info """

NEXTFLOW SILVA Classification RC-PCR V0.2
================================
samplename    : $samplename
reads         : $params.reads
outDir        : $params.outDir
codeBase      : $baseDir
threads       : $params.threads
abricate      : $params.abricate
UMILEN        : $params.UMILEN
minreadlength  : $params.minreadlength
database      : $params.database

~~~~~~~Filter parameters~~~~~~~
Depth         : $min_depth
Num_fragments : $min_fragments
Num_amplicons : $min_amplicons
Abundance     : $min_abundance

~~~~~~~~~~~Databases~~~~~~~~~~~
primerfile    : $primerfile
bedfile       : $bedfile
blastdb       : $blastdbpath+"blast"
KMAdb         : $KMAdb
refseqdb      : $refseqdb

~~~~~~~~~~~~Authors~~~~~~~~~~~~~
        J.P.M. Coolen
        B. van Wessel
================================
"""

// Clean reads (adapter and read length filter)
process '1A_clean_reads_UMI' {
    tag '1A'
    conda 'bioconda::fastp=0.23.2 bioconda::pyfastx=0.8.4 conda-forge::simplejson=3.17.0'
    input:
        set pairID, file(reads) from reads_ch1
    output:
        set file("${samplename}_R1_fastp.fastq.gz"), file("${samplename}_R2_fastp.fastq.gz") into fastp_1C
        file "${samplename}.fastp.json"
        file "${samplename}.fastp.html"
        file ".command.*"
    script:
        """
        fastp -i ${reads[0]} -o ${samplename}_R1_fastp.fastq.gz \
                                -I ${reads[1]} -O ${samplename}_R2_fastp.fastq.gz \
                                --umi_len=${UMILEN} --umi --umi_loc=per_read --umi_prefix=UMI \
                                --html ${samplename}.fastp.html --json ${samplename}.fastp.json \
                                --length_required ${minreadlength} --trim_poly_g --trim_poly_x
        """
}

// Clean reads (adapter and read length filter)
process '1B_clean_reads' {
    tag '1B'
    conda 'bioconda::fastp=0.23.2 bioconda::pyfastx=0.8.4 conda-forge::simplejson=3.17.0'
    publishDir outDir + '/fastp', mode: 'copy'
    input:
        set pairID, file(reads) from reads_ch2
    output:
        set file("${samplename}_R1_fastp.fastq.gz"), file("${samplename}_R2_fastp.fastq.gz") into fastp_1D, fastp_5
        file "${samplename}.fastp.json" into fastp_json_6B
        file "${samplename}.fastp.html"
        file ".command.*"
    script:
        """
        fastp -i ${reads[0]} -o ${samplename}_R1_fastp.fastq.gz \
                                -I ${reads[1]} -O ${samplename}_R2_fastp.fastq.gz \
                                --html ${samplename}.fastp.html --json ${samplename}.fastp.json \
                                --length_required ${minreadlength} --trim_poly_g --trim_poly_x
        """
}

// Clean reads (adapter and read length filter)
process '1C_measure_amplicon_UMI' {
    tag '1C'
    conda 'conda-forge::pandas=1.5.2 bioconda::pysam=0.20.0 anaconda::openpyxl=3.0.10'
    publishDir outDir, mode: 'copy'
    input:
        set file(forward_read), file(reverse_read) from fastp_1C
    output:
        file "*.csv"
        file ".command.*"
    script:
        """
        python $baseDir/scripts/main.py --input $forward_read --primers ${primerfile}
        """
}


// Clean reads (adapter and read length filter)
process '1D_remove_primers' {
    tag '1D'
    conda 'bioconda::ptrimmer=1.3.3'
    publishDir outDir + '/fastp', mode: 'copy'
    input:
        file reads from fastp_1D
    output:
        set file("${samplename}_R1_fastp.trim.fastq.gz"), file("${samplename}_R2_fastp.trim.fastq.gz") into fastp_2A
        file "*"
    script:
        """
        ptrimmer -t pair --ampfile ${ptrimfile} --read1 ${reads[0]} --trim1 ${samplename}_R1_fastp.trim.fastq \
        --read2 ${reads[1]} --trim2 ${samplename}_R2_fastp.trim.fastq --summary ${samplename}.summary.ampcount.txt

        gzip ${samplename}_R1_fastp.trim.fastq
        gzip ${samplename}_R2_fastp.trim.fastq
        """
}

// create KMA tool to detect 16S
// Process 2A: KMA
process '2A_KMA_FULL' {
  tag '2A'
  conda 'conda-forge::libgcc-ng=12.2.0 bioconda::kma=1.3.28'
  publishDir outDir + '/kma', mode: 'copy'
  input:
  file reads from fastp_2A
  output:
    file "${samplename}*"
    file "${samplename}.fsa" into consensus_3A
    file "${samplename}.res" into kma_2C
    file "${samplename}.mapstat" into mapstat_2C
    file "${samplename}.frag.gz" into frag_2B, frag_2C
    file "${samplename}_refseq.res" into kma_refseq_2C
    file "${samplename}_refseq.mapstat" into mapstat_refseq_2C
    file "${samplename}_refseq.frag.gz" into frag_refseq_2B, frag_refseq_2C
    file ".command.*"
  script:
    """
    kma -t_db ${KMAdb} -ipe ${reads[0]} ${reads[1]} -t ${threads} \
    -tmp -ef -ex_mode -1t1 -mq 50 -pm f -fpm f -o ${samplename}

    kma -t_db ${refseqdb} -ipe ${reads[0]} ${reads[1]} -t ${threads} \
    -tmp -ef -ex_mode -1t1 -mq 50 -pm f -fpm f -o ${samplename}_refseq
    """
}

// Map all reads to amplicons
process '2B_map_read_amplicon' {
    tag '2B'
    conda 'conda-forge::pandas=1.5.2 bioconda::pysam=0.20.0 anaconda::openpyxl=3.0.10'
    publishDir outDir + '/kma_calc', mode: 'copy'
    input:
        file frag_file from frag_2B
        file frag_file_refseq from frag_refseq_2B
    output:
        file "${samplename}_amp_annot.csv" into ampread_2C
        file "${samplename}_refseq_amp_annot.csv" into ampread_refseq_2C
        file ".command.*"
    script:
        """
        python ${baseDir}/bin/amplicon_per_read.py -i ${frag_file} -s ${samplename}
        python ${baseDir}/bin/amplicon_per_read.py -i ${frag_file_refseq} -s ${samplename}_refseq
        """
}

// Add calculations to KMA.res output
// Process 2C: Add stats to KMA.res
process '2C_KMA_calculations' {
  tag '2C'
  conda 'conda-forge::pandas=1.5.2 bioconda::pysam=0.20.0 anaconda::openpyxl=3.0.10'
  publishDir outDir + '/kma_calc', mode: 'copy'
  input:
  file mapstat from mapstat_2C
  file res from kma_2C
  file frag from frag_2C
  file ampmap from ampread_2C
  file mapstat_refseq from mapstat_refseq_2C
  file res_refseq from kma_refseq_2C
  file frag_refseq from frag_refseq_2C
  file ampmap_refseq from ampread_refseq_2C
  output:
    file "${samplename}.res.full" into kma_4A, kma_6B
    file "${samplename}.res.nonredundant" into kma_nr_4B, kma_nr_6B
    file "${samplename}_refseq.res.full" into kma_refseq_6B
    file "${samplename}_refseq.res.nonredundant" into kma_nr_refseq_6B
    file ".command.*"
  script:
    """
    python ${baseDir}/bin/abundance.py --mapstat ${mapstat} --res ${res} --frag ${frag} --ampmap ${ampmap} \
        --mindepth ${min_depth} --minfragments ${min_fragments} --minamps ${min_amplicons} \
        --minabundance ${min_abundance}

    python ${baseDir}/bin/abundance.py --mapstat ${mapstat_refseq} --res ${res_refseq} --frag ${frag_refseq} --ampmap ${ampmap_refseq} \
        --mindepth ${min_depth} --minfragments ${min_fragments} --minamps ${min_amplicons} \
        --minabundance ${min_abundance}
    """
}

// create abricate to detect 16S/18S SILVA
// Process 3A: abricate
process '3A_abricate' {
  tag '3A'
  conda 'bioconda::abricate=1.0.1'
  publishDir outDir + '/abricate', mode: 'copy'
  input:
    file consensus from consensus_3A
  output:
    file "${samplename}_blast.txt" into blast_6B
    file ".command.*"
  script:
    if(abricate==true)
    """
    abricate --datadir ${blastdbpath} --db blast ${consensus} --mincov 30 --minid 60 --threads ${threads}  > ${samplename}_blast.txt
    """
    else if(abricate==false)
    """
    echo 'none' > ${samplename}_blast.txt
    """
}

// SILVA database circle packing visualization using nodejs
process '4A_circle_packing_viz' {
    tag '4A'
    errorStrategy 'ignore'
    conda "${baseDir}/conda/env-nodejs"
    publishDir outDir + '/report/viz', mode: 'copy'
    input:
        file kma from kma_4A
    output:
        file ".command.*"
    script:
        """
        python ${baseDir}/conda/env-nodejs/Circle-packing-visualization/data-processing/circle-packing-parsing.py -i "${outDir}/kma" \
        -o ${baseDir}/conda/env-nodejs/Circle-packing-visualization/Data.csv

        cd ${baseDir}/conda/env-nodejs/Circle-packing-visualization/

        #excute nodejs code
        npm run build

        # copy files manual to report folder
        mkdir -p ${outDir}/report/viz
        cp index.html ${outDir}/report/viz
        cp -r dist ${outDir}/report/viz/
        cp style.css ${outDir}/report/viz
        cp ${baseDir}/conda/env-nodejs/Circle-packing-visualization/Data.csv ${outDir}/report/viz
        """
}

// Visualization using sankeyplot
process '4B_sankey_viz' {
    tag '4B'
    conda 'conda-forge::pandas=1.5.2 plotly::plotly=5.13.0 conda-forge::python-kaleido=0.2.1'
    publishDir outDir + '/report/viz', mode: 'copy'
    input:
        file res from kma_nr_4B
    output:
        file ".command.*"
        file "sankey.png" into sankey_6B
    script:
        """
        python ${baseDir}/bin/sankey.py --res ${res}
        """
}

// Process 5: multiQC
process '5_multiQC' {
  tag '5'
  conda 'conda-forge::lzstring=1.0.4 bioconda::multiqc=1.14'
  publishDir outDir + '/QC', mode: 'copy'
  input:
  file reads from fastp_5
  output:
    file "*.html"
    file ".command.*"
  script:
    """
    multiqc ${outDir}/fastp/
    """
}

// Process 6A: obtain run parameters
process '6A_parameters' {
    tag '6A'
    publishDir outDir + '/report', mode: 'copy'
    input:
    output:
        file "parameters.txt" into params_6B
    script:
        """
        touch parameters.txt
        echo "Parameter\tValue" >> parameters.txt
        echo "Reads\t$params.reads" >> parameters.txt
        echo "Database\t$params.database" >> parameters.txt
        echo "Refseq database\t$params.refseq" >> parameters.txt
        echo "abricate:\t$params.abricate" >> parameters.txt
        echo "minreadlength:\t$params.minreadlength" >> parameters.txt
        echo "UMI length:\t$params.UMILEN" >> parameters.txt
        echo "mindepth:\t$min_depth" >> parameters.txt
        echo "minfragments:\t$min_fragments" >> parameters.txt
        echo "minamplicons:\t$min_amplicons" >> parameters.txt
        echo "minabundance:\t$min_abundance" >> parameters.txt
        echo "mincoverage:\t$min_coverage" >> parameters.txt
        """
}

// Process 6B: generate a report for interpretation by the clinician (or for research purposes)
process '6B_report' {
    tag '6B'
    conda 'conda-forge::jinja2=3.1.2 conda-forge::weasyprint=57.2 conda-forge::simplejson=3.18.1 conda-forge::matplotlib=3.6.3 conda-forge::pandas=1.5.2 conda-forge::xorg-libxau=1.0.9'
    publishDir outDir + '/report', mode: 'copy'
    input:
        file params from params_6B
        file blast from blast_6B
        file kma from kma_6B
        file kma_nr from kma_nr_6B
        file sankey from sankey_6B
        file json from fastp_json_6B
        file kma_refseq from kma_refseq_6B
        file kma_nr_refseq from kma_nr_refseq_6B
    output:
        file "${samplename}.html"
        file "${samplename}.pdf"
        file ".command.*"
    script:
        """
        $reporter --sampleName ${samplename} --params ${params} --blast ${blast} \
        --kma ${kma} --kma_nr ${kma_nr} --sankey "${outDir}/report/viz/sankey.png" --fastp ${json} \
        --kma_refseq ${kma_refseq} --kma_nr_refseq ${kma_nr_refseq}
        """
}