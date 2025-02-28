$HOSTNAME = ""
params.outdir = 'results'  


if (!params.reference_genome){params.reference_genome = ""} 
if (!params.reads){params.reads = ""} 
if (!params.mate){params.mate = ""} 
if (!params.metadata){params.metadata = ""} 
if (!params.probe_set){params.probe_set = ""} 
if (!params.in_cyt_assist_img_archive){params.in_cyt_assist_img_archive = ""} 

g_6_0_g_1 = file(params.reference_genome, type: 'any')
if (params.reads){
Channel
	.fromFilePairs( params.reads,checkExists:true , size: params.mate == "single" ? 1 : params.mate == "pair" ? 2 : params.mate == "triple" ? 3 : params.mate == "quadruple" ? 4 : -1 ) 
	.set{g_8_1_g_1}
  } else {  
	g_8_1_g_1 = Channel.empty()
 }

Channel.value(params.mate).set{g_9_2_g_1}
g_10_3_g_1 = file(params.metadata, type: 'any')
g_16_4_g_1 = file(params.probe_set, type: 'any')
g_17_5_g_1 = file(params.in_cyt_assist_img_archive, type: 'any')

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 30
    $MEMORY = 120
}
//* platform
//* platform
//* autofill

process Space_Ranger_Count {

input:
 path reference_genome
 tuple val(name), file(reads)
 val mate
 path metadata
 path probe_set
 path in_cyt_assist_img_archive

output:
 tuple val(name), file("${name}.tar.gz")  ,emit:g_1_space_ranger_out_targz00_g_3 

container "quay.io/viascientific/spaceranger:3.1.2"


script:

sample_id = name
nameAll = reads.toString()
nameArray = nameAll.split(' ')
if (mate == "pair"){
    read1 = nameArray[0]
    read2 = nameArray[1]
    if (nameAll.contains('.gz')) {
        runGzip = ''
    } else {
    	read1raw = read1
        read2raw = read2
        read1 = read1raw + ".gz"
        read2 = read2raw + ".gz"
        runGzip = "gzip -f ${read1raw} ${read2raw}"
    }
    mvReads = "mv " +read1 +" READS/"+ name + "_S1_L001_R1_001.fastq.gz && mv " +read2 +" READS/"+ name + "_S1_L001_R2_001.fastq.gz"  
} else {
    read1 = nameArray[0]
    if (nameAll.contains('.gz')) {
        runGzip = ''
    } else {
    	read1raw = read1
        read1 = read1raw + ".gz"
        runGzip = "gzip -f ${read1raw}"
    }
    mvReads = "mv " +read1 +" READS/"+ name + "_S1_L001_R1_001.fastq.gz"
}

localmem = task.memory.toGiga().intValue()
localcores = task.cpus - 2

"""
echo "=======Prepare Reads======="
# The following naming for FASTQ files is expected ${name}_S1_L00[Lane Number]_[Read Type]_001.fastq.gz
$runGzip
mkdir READS
$mvReads

ls -l READS

echo "=======Variables======="
echo "Reads: $reads"
echo "Sample name: $sample_id"

export usable_cores=\$(( \$(nproc) -2 ))
echo "Spaceranger count requested cores: $localcores"
echo "Spaceranger count requested memory: $localmem"

echo "=======Extract Cytassist archive======="
mkdir -p IMAGES

unzip -j $in_cyt_assist_img_archive -d IMAGES || true

echo "=======Inferring correct Cytassist image======="
export inferred_cyt_image=\$(find_slide.sh IMAGES ${metadata} ${name})

echo "=======Preparing reference======="
echo "Reference: $reference_genome"
mkdir REF
tar -C REF/ --strip-components=1 -xzf $reference_genome

echo "=======Running Spaceranger======="
spaceranger count \
    --id="${name}" \
    --sample="$sample_id" \
	--transcriptome="REF" \
	--fastqs="READS" \
	--probe-set="$probe_set" \
	--cytaimage="\$inferred_cyt_image" \
	--localcores="$localcores"\
	--localmem="$localmem" \
	--disable-ui \
	--create-bam=false
	
echo "=======Processing Spaceranger outputs======="
tar -zcf ${name}.tar.gz ${name}
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 8
    $MEMORY = 20
}
//* platform
//* platform
//* autofill

process bin2cell {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample_name}.cell_qc_and_binning.html$/) "CellQC_and_binning/$filename"}
input:
 tuple val(sample_name), path(space_ranger_out)

output:
 path "${sample_name}.bin2cell.h5ad"  ,emit:g_2_h5ad00_g_13 
 path "${sample_name}.cell_qc_and_binning.html"  ,emit:g_2_outputHTML11 

container "quay.io/sosazuwavia/bin2cell_voila:2.1"

script:

out_nb = sample_name + ".cell_qc_and_binning.ipynb"

out_spaceranger_dir = "SPACE_RANGER_OUTPUT"
sample_spaceranger_output = "${out_spaceranger_dir}/${sample_name}/outs"
square_002_bin_path = "${sample_spaceranger_output}/binned_outputs/square_002um"
source_image_path = "${sample_spaceranger_output}/spatial/cytassist_image.tiff"

organism = params.bin2cell.organism

microns_per_pixel = params.bin2cell.microns_per_pixel
min_cells = params.bin2cell.min_cells
min_genes = params.bin2cell.min_genes

top_variable_genes = params.bin2cell.top_variable_genes


"""
export CELL_BINNING_NOTEBOOK_PATH=\$(which cell_qc_and_binning.ipynb)

mkdir "$out_spaceranger_dir"
tar -xzf "$space_ranger_out" -C "$out_spaceranger_dir"

echo "===LIST DIR BEFORE notebook interpolation==="
ls -r *

papermill --prepare-only \
  "\${CELL_BINNING_NOTEBOOK_PATH}" "$out_nb" \
  -p organism "$organism" \
  -p sample_id "$sample_name" \
  -p source_image_path "$source_image_path" \
  -p square_002_bin_path "$square_002_bin_path" \
  -p min_cells "$min_cells" \
  -p min_genes "$min_genes" \
  -p top_variable_genes "$top_variable_genes" \
  -p microns_per_pixel "$microns_per_pixel" \
  -p working_dir "\$(pwd)"

echo "===LIST DIR BEFORE notebook generate html==="
ls -r *

jupyter nbconvert --to html --execute "$out_nb"

echo "===LIST DIR AFTER notebook generate html==="
ls -r *
"""

}

// Defaults requirements from: https://www.10xgenomics.com/support/software/space-ranger/downloads/space-ranger-system-requirements
// TODO: Set requirements to: 32 cores and 128 memory
//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 8
    $MEMORY = 20
}
//* platform
//* platform
//* autofill

process space_ranger_adapter {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_web_summary.html$/) "web_summary/$filename"}
input:
 tuple val(name), path(in_targz)

output:
 path "${name}_cloupe.cloupe"  ,emit:g_3_cloupe00 
 tuple val(name), file("${name}_feature_slice.h5")  ,emit:g_3_h5_file11 
 path "${name}_web_summary.html"  ,emit:g_3_outputFileHTML22 
 path "${name}_metrics_summary.csv"  ,emit:g_3_outFileTSV33 
 tuple val(name), file("${name}_spatial")  ,emit:g_3_outputDir44 
 tuple val(name), file("${name}_molecule_info.h5")  ,emit:g_3_h5_file55 
 tuple val(name), file("${name}_filtered_feature_bc_matrix.h5")  ,emit:g_3_h5_file66 
 tuple val(name), file("${name}_raw_feature_bc_matrix.h5")  ,emit:g_3_h5_file77 
 path "${name}_outs"  ,emit:g_3_outputDir88 

container "quay.io/viascientific/spaceranger:3.1.2"

script:

sample_name = name
"""
echo "=======Prepare Outputs======="
echo "Sample Name: $sample_name"

mkdir $sample_name
tar -C $sample_name --strip-components=1 -xzf $in_targz


ls -l $sample_name
echo "Sample output dir" && ls -l ${sample_name}/outs

echo "=======Processing Spaceranger outputs======="
mv ${sample_name}/outs ${name}_outs
rm -rf ${sample_name}

# Metrics
cp ${name}_outs/web_summary.html ${name}_web_summary.html
cp ${name}_outs/metrics_summary.csv "${name}_metrics_summary.csv"

cp ${name}_outs/molecule_info.h5 ${name}_molecule_info.h5

# Moving Standard resolution 008um h5 files
cp ${name}_outs/binned_outputs/square_008um/filtered_feature_bc_matrix.h5 ${name}_filtered_feature_bc_matrix.h5
cp ${name}_outs/binned_outputs/square_008um/raw_feature_bc_matrix.h5 ${name}_raw_feature_bc_matrix.h5

# Visium HD special h5 file for 2um processing: https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/space-ranger-feature-slice-h5
cp ${name}_outs/feature_slice.h5 ${name}_feature_slice.h5

# Spatial outputs
cp -r ${name}_outs/spatial ${name}_spatial

# Cloupe 8um data
cp ${name}_outs/binned_outputs/square_008um/cloupe.cloupe ${name}_cloupe.cloupe

"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 8
    $MEMORY = 60
}
//* platform
//* platform
//* autofill

process MergeH5ad {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /combined.h5ad$/) "merged_h5ad/$filename"}
input:
 path in_h5ads

output:
 path "combined.h5ad"  ,emit:g_13_h5ad00 

container "quay.io/sosazuwavia/bin2cell_voila:2.1"

script:
"""
export MERGE_SCRIPT=\$(which merge_h5ads.py)

python3 \$MERGE_SCRIPT --input ${in_h5ads.join(' ')} --output combined.h5ad
"""
}


workflow {


Space_Ranger_Count(g_6_0_g_1,g_8_1_g_1,g_9_2_g_1,g_10_3_g_1,g_16_4_g_1,g_17_5_g_1)
g_1_space_ranger_out_targz00_g_3 = Space_Ranger_Count.out.g_1_space_ranger_out_targz00_g_3
(g_1_space_ranger_out_targz00_g_2) = [g_1_space_ranger_out_targz00_g_3]


bin2cell(g_1_space_ranger_out_targz00_g_2)
g_2_h5ad00_g_13 = bin2cell.out.g_2_h5ad00_g_13
g_2_outputHTML11 = bin2cell.out.g_2_outputHTML11


space_ranger_adapter(g_1_space_ranger_out_targz00_g_3)
g_3_cloupe00 = space_ranger_adapter.out.g_3_cloupe00
g_3_h5_file11 = space_ranger_adapter.out.g_3_h5_file11
g_3_outputFileHTML22 = space_ranger_adapter.out.g_3_outputFileHTML22
g_3_outFileTSV33 = space_ranger_adapter.out.g_3_outFileTSV33
g_3_outputDir44 = space_ranger_adapter.out.g_3_outputDir44
g_3_h5_file55 = space_ranger_adapter.out.g_3_h5_file55
g_3_h5_file66 = space_ranger_adapter.out.g_3_h5_file66
g_3_h5_file77 = space_ranger_adapter.out.g_3_h5_file77
g_3_outputDir88 = space_ranger_adapter.out.g_3_outputDir88


MergeH5ad(g_2_h5ad00_g_13.collect())
g_13_h5ad00 = MergeH5ad.out.g_13_h5ad00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
