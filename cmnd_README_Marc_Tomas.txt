# Folder to store results
# from ATAC-seq hands-on session

4. EN‐TEx ATAC‐seq data: downstream analyses

Move to folder ATAC-seq, and create folders to store bigBed data files and peaks analyses files. Make sure the files are organized in a consistent way as done for ChIP-seq.
Retrieve from a newly generated metadata file ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid_colon for the same donor used in the previous sections. Hint: have a look at what we did here. Make sure your md5sum values coincide with the ones provided by ENCODE.
For each tissue, run an intersection analysis using BEDTools: report 1) the number of peaks that intersect promoter regions, 2) the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions). Hint: have a look at what we did here and here.

Create folders

mkdir {bigBed,peaks,data}

Download metadata

wget -O data/metadata.tsv \
"https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&assay_title=ATAC-seq&assembly=GRCh38&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&format=tsv"

Select bigBed pseudoreplicated peaks

grep -F "bigBed" data/metadata.tsv | \
grep -F "pseudoreplicated" | \
grep -E "stomach|sigmoid"

Download bigBed files

grep -F "bigBed" data/metadata.tsv | \
grep -F "pseudoreplicated" | \
grep -E "stomach|sigmoid" | \
awk 'BEGIN{FS="\t"}{print $1}' | \
while read id; do
    wget -P bigBed "https://www.encodeproject.org/files/$id/@@download/$id.bigBed"
done

Validate md5sum

cd bigBed
for f in *.bigBed; do
    echo "$f"
    md5sum "$f"
done
cd ..

Organize by tissue

mkdir -p bigBed/stomach bigBed/sigmoid_colon
mv bigBed/ENCFF762IFP.bigBed bigBed/stomach/
mv bigBed/ENCFF287UHP.bigBed bigBed/sigmoid_colon/

Enter to the Docker

docker run -v /media/marc/d_marc/Marc/Master_Data_Omics/Epigenomics/epigenomics_uvic:/media/marc/d_marc/Marc/Master_Data_Omics/Epigenomics/epigenomics_uvic -w /media/marc/d_marc/Marc/Master_Data_Omics/Epigenomics/epigenomics_uvic --rm -it dgarrimar/epigenomics_course

Convert bigBed to BED 

mkdir -p data/bed.files
bigBedToBed bigBed/stomach/ENCFF762IFP.bigBed data/bed.files/stomach.ATAC.bed
bigBedToBed bigBed/sigmoid_colon/ENCFF287UHP.bigBed data/bed.files/sigmoid_colon.ATAC.bed

Intersect with promoters

bedtools intersect \
  -a data/bed.files/stomach.ATAC.bed \
  -b ../ChIP-seq/annotation/gencode.v24.protein.coding.non.redundant.TSS.bed \
  -u | wc -l

bedtools intersect \
  -a data/bed.files/sigmoid_colon.ATAC.bed \
  -b ../ChIP-seq/annotation/gencode.v24.protein.coding.non.redundant.TSS.bed \
  -u | wc -l

Count total peaks

wc -l data/bed.files/stomach.ATAC.bed
wc -l data/bed.files/sigmoid_colon.ATAC.bed

Intersect with gene body

bedtools intersect \
  -a data/bed.files/stomach.ATAC.bed \
  -b ../ChIP-seq/annotation/gencode.v24.protein.coding.gene.body.bed \
  -u | wc -l

bedtools intersect \
  -a data/bed.files/sigmoid_colon.ATAC.bed \
  -b ../ChIP-seq/annotation/gencode.v24.protein.coding.gene.body.bed \
  -u | wc -l


Final results

Stomach:
- Total peaks: 103609
- Peaks in promoters: 33311
- Peaks inside gene body: 69072
- Peaks outside genes: 34537

Sigmoid colon:
- Total peaks: 110999
- Peaks in promoters: 35813
- Peaks inside gene body: 73964
- Peaks outside genes: 37035

5. Distal regulatory activity

From section 4., you should have obtained a set of ATAC-seq peaks in stomach and sigmoid_colon that lie outside gene coordinates.

We will use these peaks as a starting point to build a catalogue of distal regulatory regions.

Task 1: Create a folder regulatory_elements inside epigenomics_uvic. This will be the folder where you store all your subsequent results.

mkdir ../regulatory_elements


Task 2: Distal regulatory regions are usually found to be flanked by both H3K27ac and H3K4me1. From your starting catalogue of open regions in each tissue, select those that overlap peaks of H3K27ac AND H3K4me1 in the corresponding tissue. You will get a list of candidate distal regulatory elements for each tissue. How many are they?

# Distal peaks
bedtools intersect -a ../ATAC-seq/data/bed.files/stomach.ATAC.bed -b ../ChIP-seq/annotation/gencode.v24.protein.coding.gene.body.bed -v > stomach.distal.ATAC.bed
bedtools intersect -a ../ATAC-seq/data/bed.files/sigmoid_colon.ATAC.bed -b ../ChIP-seq/annotation/gencode.v24.protein.coding.gene.body.bed -v > sigmoid.distal.ATAC.bed

# Final regulatory elements
bedtools intersect -a stomach.distal.ATAC.bed -b ../ChIP-seq/data/bed.files/stomach.H3K27ac.bed | \
bedtools intersect -a - -b ../ChIP-seq/data/bed.files/stomach.H3K4me1.bed > stomach.regulatory.elements.bed

bedtools intersect -a sigmoid.distal.ATAC.bed -b ../ChIP-seq/data/bed.files/sigmoid_colon.H3K27ac.bed | \
bedtools intersect -a - -b ../ChIP-seq/data/bed.files/sigmoid_colon.H3K4me1.bed > sigmoid.regulatory.elements.bed


wc -l stomach.regulatory.elements.bed

9034 stomach.regulatory.elements.bed

wc -l sigmoid.regulatory.elements.bed

2781 sigmoid.regulatory.elements.bed


Here we can see the differences between the stomach and colon, were the stomach has a high enrichment of regulatory elements.  


Task 3: Focus on regulatory elements that are located on chromosome 1 (hint: to parse a file based on the value of a specific column, have a look at what we did here), and generate a file regulatory.elements.starts.tsv that contains the name of the regulatory region (i.e. the name of the original ATAC-seq peak) and the start (5') coordinate of the region.

awk 'BEGIN{FS=OFS="\t"}$1=="chr1"{print $4, $2}' sigmoid.regulatory.elements.bed > regulatory.elements.starts.tsv

Task 4: Focus on protein-coding genes located on chromosome 1. From the BED file of gene body coordinates that you generated here, prepare a tab-separated file called gene.starts.tsv which will store the name of the gene in the first column, and the start coordinate of the gene on the second column (REMEMBER: for genes located on the minus strand, the start coordinate will be at the 3'). Use the command below as a starting point:

awk 'BEGIN{FS=OFS="\t"}$1=="chr1"{if ($6=="+"){start=$2} else {start=$3}; print $4, start}' ../ChIP-seq/annotation/gencode.v24.protein.coding.gene.body.bed > gene.starts.tsv

Task 5: Download or copy this python script inside the epigenomics_uvic/bin folder. Have a look at the help page of this script to understand how it works:
python ../bin/get.distance.py -h

This script takes as input two distinct arguments: 1) --input corresponds to the file gene.starts.tsv (i.e. the file you generated in Task #4); 2) --start corresponds to the 5' coordinate of a regulatory element. Complete the python script so that for a given coordinate --start the script returns the closest gene, the start of the gene and the distance of the regulatory element.

To make sure your script is working fine, run the following command:

python /media/marc/d_marc/Marc/Master_Data_Omics/Epigenomics/epigenomics_uvic/bin/get.distance.py --input gene.starts.tsv --start 980000

You should be getting this result:
ENSG00000187642.9	982093 2093

Task 6. For each regulatory element contained in the file regulatory.elements.starts.tsv, retrieve the closest gene and the distance to the closest gene using the python script you created above. Use the command below as a starting point:

cat regulatory.elements.starts.tsv | while read element start; do
    awk -v s="$start" 'BEGIN{min=1e12} {dist=(s-$2)^2; dist=sqrt(dist); if(dist<min){min=dist; id=$1; st=$2}} END{print id "\t" st "\t" min}' gene.starts.tsv
done > regulatoryElements.genes.distances.tsv

Task 7: Use R to compute the mean and the median of the distances stored in regulatoryElements.genes.distances.tsv.

Rscript -e 'dades <- read.table("regulatoryElements.genes.distances.tsv", header=FALSE); cat("Mean:", mean(dades$V3), "\n"); cat("Median:", median(dades$V3))'

Mean: 53964.91 
Median: 28727

Finally, this values tell as that the a asymmetric distribution were the majority of the enhancers are closer to his target gene. 