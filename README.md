This pipeline performs spatial cell binning and QC on 2um binned Visium HD data. It begins with spaceranger count to process raw FASTQ files, producing aligned gene expression matrices and image data. The pipeline then proceeds through a Papermill-executed Jupyter notebook which:
	•	Loads Visium HD data and metadata
	•	Scales the high-resolution H&E image to match spatial coordinates
	•	Applies destriping and StarDist-based cell segmentation
	•	Maps segmentation labels back onto spatial transcriptomics spots
	•	Converts spatial bins to single-cell approximations
	•	Performs cell- and gene-level filtering
	•	Calculates highly variable genes, normalization, and log-transformation
	•	Produces visualizations such as spatial plots, QC histograms, PCA/UMAP, and clustering
	•	Outputs a processed .h5ad file for downstream use in Python or R (e.g., Seurat via SeuratDisk)

User inputs such as microns_per_pixel, minimum genes/cells, and target image paths allow customization for different sample types and resolutions. Final outputs include HTML reports and an annotated AnnData object compatible with standard single-cell analysis tools.

Example Input Dataset:
```
gs://bucket/folder1/SAMPLE1_A1_S1_L001_R1_001.fastq.gz
gs://bucket/folder1/SAMPLE1_A1_S1_L001_R2_001.fastq.gz
gs://bucket/folder1/SAMPLE1_A1_S1_L002_R1_001.fastq.gz
gs://bucket/folder1/SAMPLE1_A1_S1_L002_R2_001.fastq.gz
gs://bucket/folder1/SAMPLE1_A1_S1_L003_R1_001.fastq.gz
gs://bucket/folder1/SAMPLE1_A1_S1_L003_R2_001.fastq.gz
gs://bucket/folder1/SAMPLE1_A1_S1_L004_R1_001.fastq.gz
gs://bucket/folder1/SAMPLE1_A1_S1_L004_R2_001.fastq.gz
gs://bucket/folder1/SAMPLE2_A2_S2_L001_R1_001.fastq.gz
gs://bucket/folder1/SAMPLE2_A2_S2_L001_R2_001.fastq.gz
gs://bucket/folder1/cytassist_image.tiff
gs://bucket/folder1/filtered_feature_bc_matrix.h5
gs://bucket/folder1/probe_set.csv
gs://bucket/folder1/micr_image.tiff
``` 

Example samplesheet.csv file:
| sample_id   | sample_folder         | cyt_assist_image                                       | microscope_image                                   |
|-------------|-----------------------|--------------------------------------------------------|----------------------------------------------------|
| SAMPLE1_A1  | gs://bucket/folder1   | gs://bucket/folder1/cytassist_image.tiff               | gs://bucket/folder1/micr_image.tiff                |
| SAMPLE2_A1  | gs://bucket/folder2   | gs://bucket/folder2/cytassist_image.tiff               | gs://bucket/folder2/micr_image.tiff                |
