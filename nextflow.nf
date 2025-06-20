$HOSTNAME = ""
params.outdir = 'results'  


if (!params.reference_genome){params.reference_genome = ""} 
if (!params.samplesheet){params.samplesheet = ""} 
if (!params.probe_set){params.probe_set = ""} 
if (!params.metadata){params.metadata = ""} 

g_6_0_g_1 = file(params.reference_genome, type: 'any')
if (params.samplesheet){
   Channel.fromPath(params.samplesheet, type: 'any').map{ file -> tuple(file.baseName, file) }.set{g_10_1_g_1}
} else {
	g_10_1_g_1 = Channel.empty()
}
g_16_2_g_1 = file(params.probe_set, type: 'any')
g_20_1_g_2 = file(params.metadata, type: 'any')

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
 tuple val(sample_id), file(fastq_1), file(fastq_2), file(target_cytassist_img), file(target_microscope_image)
 path probe_set

output:
 tuple val(sample_id), file("${sample_id}.tar.gz")  ,emit:g_1_space_ranger_out_targz00_g_3 
 path "microscope.brightfield_image.tif" ,optional:true  ,emit:g_1_tiff_file12_g_2 

disk 1500.GB 
container "quay.io/viascientific/spaceranger:3.1.2"


script:

in_cyt_assist = target_cytassist_img.toString().replaceFirst(/\.gz$/, '')

in_microscope_img = ""
in_pregz_microscope_img = ""

if (target_microscope_image && target_microscope_image.exists() && target_microscope_image.size() > 0) {
	in_pregz_microscope_img = target_microscope_image.toString()
    in_microscope_img = target_microscope_image.toString().replaceFirst(/\.gz$/, '')
} else {
    println "No valid microscope image provided or the file is empty."
}


println "FASTQ 1: $fastq_1\nFASTQ 2: $fastq_2"
println "CytAssist Image: $in_cyt_assist\nMicroscope image: $in_microscope_img"
mvReads = "mv $fastq_1 $fastq_2 READS/"

localmem = task.memory.toGiga().intValue()
localcores = task.cpus - 2

"""
echo "=======Prepare Reads======="
# The following naming for FASTQ files is expected {sample_id}_S1_L00[Lane Number]_[Read Type]_001.fastq.gz

mkdir READS
$mvReads

ls -l READS

echo "=======Variables======="
echo "Sample name: $sample_id"

echo "Spaceranger count requested cores: $localcores"
echo "Spaceranger count requested memory: $localmem"

echo "=======Extract Cytassist archive======="

if [[ "$target_cytassist_img" == *.gz ]]; then
    echo "Gunzip CytAssist image"
    gunzip -c "$target_cytassist_img" > "$in_cyt_assist"
fi

echo "=======Microscope Image handling======="

if [[ "$in_pregz_microscope_img" == *.gz ]]; then
    echo "Gunzip Microscope image"
    gunzip -c "$in_pregz_microscope_img" > "${in_microscope_img}"
fi

if [ -f "$in_microscope_img" ]; then
	echo "Microscope image provided"
    export microscope_cmd="--image ${in_microscope_img}"
else
	echo "No microscope image provided"
    export microscope_cmd=""
fi

echo "=======Preparing reference======="
echo "Reference: $reference_genome"
mkdir REF
tar -C REF/ --strip-components=1 -xzf $reference_genome

echo "=======Running Spaceranger======="
spaceranger count \
    --id="${sample_id}" \
    --sample="$sample_id" \
	--transcriptome="REF" \
	--fastqs="READS" \
	--probe-set="$probe_set" \
	--cytaimage="$in_cyt_assist" \
	--localcores="$localcores"\
	--localmem="$localmem" \
	--disable-ui \
	--create-bam=false \$microscope_cmd

echo "=======Processing Spaceranger outputs======="
tar --no-same-owner -zcf ${sample_id}.tar.gz ${sample_id}

if [ -f "$in_microscope_img" ]; then
	mv "${in_microscope_img}" "microscope.brightfield_image.tif"
fi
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

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample_name}_binned_qc_processed.h5ad$/) "output_h5ad/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample_name}.cell_binning_and_qc.html$/) "CellQC_and_binning/$filename"}
input:
 tuple val(sample_name), path(space_ranger_out)
 path metadata
 path microscope_image

output:
 tuple val(sample_name), file("${sample_name}_binned_qc_processed.h5ad")  ,emit:g_2_h5ad00_g_22 
 path "${sample_name}.cell_binning_and_qc.html"  ,emit:g_2_outputHTML11 

container "quay.io/viascientific/bin2cell_voila:2.1"

script:

out_nb = sample_name + ".cell_binning_and_qc.ipynb"

out_spaceranger_dir = "SPACE_RANGER_OUTPUT"
sample_spaceranger_output = "${out_spaceranger_dir}/${sample_name}/outs"
square_002_bin_path = "${sample_spaceranger_output}/binned_outputs/square_002um"
source_image_path = microscope_image.toString().trim()

// --Notebook Parameters--
organism = params.bin2cell.organism
microns_per_pixel = params.bin2cell.microns_per_pixel
min_cells = params.bin2cell.min_cells
min_genes = params.bin2cell.min_genes
min_bins_per_cell = params.bin2cell.min_bins_per_cell
n_pca = params.bin2cell.n_pca
top_variable_genes = params.bin2cell.top_variable_genes


"""
export CELL_BINNING_NOTEBOOK_PATH=\$(which cell_binning_and_qc.ipynb)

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
  -p min_bins_per_cell "$min_bins_per_cell" \
  -p n_pca "$n_pca" \
  -p top_variable_genes "$top_variable_genes" \
  -p microns_per_pixel "$microns_per_pixel" \
  -p working_dir "\$(pwd)" \
  -p metadata "${metadata}"

echo "===LIST DIR BEFORE notebook generate html==="
ls -r *

jupyter nbconvert --to html \
  --no-input \
  --TagRemovePreprocessor.enabled=True \
  --TagRemovePreprocessor.remove_cell_tags='["hide_input"]' \
  --execute "$out_nb"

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
    $CPU  = 10
    $MEMORY = 40
}
//* platform
//* platform
//* autofill

process spatial_h5ad_to_seurat {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample_name}.rds$/) "outputParam/$filename"}
input:
 tuple val(sample_name), file(h5ad)

output:
 path "${sample_name}.rds"  ,emit:g_22_rdsFile00_g_24 

container 'quay.io/mustafapir/schard:1.0.3'

script:

"""
Rscript -e "seurat_obj <- schard::h5ad2seurat_spatial('${h5ad}'); saveRDS(seurat_obj, '${sample_name}.rds')"
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 50
}
//* platform
//* platform
//* autofill

process Merge_Seurat_Objects {

input:
 path seurat_obj

output:
 path "merged_filtered_seurat.rds"  ,emit:g_24_rdsFile00 

container "quay.io/viascientific/scrna_seurat:2.0"

shell:

'''
#!/usr/bin/env Rscript

library(Seurat)
list_of_samples <- list.files(pattern = "*.rds")

if (length(list_of_samples)==1) {
	list_of_seurat=list()
	obj = readRDS(list_of_samples[1])
	list_of_seurat[[list_of_samples[1]]]=obj
} else {
list_of_seurat <- list()
for(i in 1:length(list_of_samples)){
  # print name
  print(list_of_samples[i])
  list_of_seurat[[i]] <- readRDS(list_of_samples[i])
}

}
saveRDS(list_of_seurat, file="merged_filtered_seurat.rds")

'''


}


workflow {


Space_Ranger_Count(g_6_0_g_1,g_10_1_g_1.map{i-> return i[1]}.splitCsv(header: true, sep: '\t').map { line -> tuple(line.sample_name, file(line.fastq_1), file(line.fastq_2), file(line.cyt_assist_image), line.microscope_image?.trim()?file(line.microscope_image):null )},g_16_2_g_1)
g_1_space_ranger_out_targz00_g_3 = Space_Ranger_Count.out.g_1_space_ranger_out_targz00_g_3
(g_1_space_ranger_out_targz00_g_2) = [g_1_space_ranger_out_targz00_g_3]
g_1_tiff_file12_g_2 = Space_Ranger_Count.out.g_1_tiff_file12_g_2


bin2cell(g_1_space_ranger_out_targz00_g_2,g_20_1_g_2,g_1_tiff_file12_g_2)
g_2_h5ad00_g_22 = bin2cell.out.g_2_h5ad00_g_22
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


spatial_h5ad_to_seurat(g_2_h5ad00_g_22)
g_22_rdsFile00_g_24 = spatial_h5ad_to_seurat.out.g_22_rdsFile00_g_24


Merge_Seurat_Objects(g_22_rdsFile00_g_24.collect())
g_24_rdsFile00 = Merge_Seurat_Objects.out.g_24_rdsFile00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
