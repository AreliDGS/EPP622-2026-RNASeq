#!/bin/bash
# Collects every number needed to update the wiki into one text file
# Run it with:  bash scripts/collect_results.sh     (after 03c has finished)
cd /lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq
OUT=results/summary_for_wiki.txt

{
echo "########## 0. JOBS"
sacct -u $USER -S 2026-11-20 --format=JobID,JobName%22,State,Elapsed -X

echo; echo "########## 0. OUTPUT FILES"
ls -lh results/01_qc_raw/*.html results/02_trimmed/*.html results/02_trimmed/multiqc_raw_and_trimmed/*.html results/03_alignment/*.html results/04_counts/*.html 2>&1
ls -lh results/03_alignment/*.bam results/04_counts/gene_counts.txt* results/05_deseq2 results/06_enrichment 2>&1

echo; echo "########## 1. RAW QC: new vs old run (SAME means the numbers on page 1 stay)"
diff -q old_run/01_qc_raw/multiqc_raw_report_data/multiqc_general_stats.txt results/01_qc_raw/multiqc_raw_report_data/multiqc_general_stats.txt && echo SAME
column -t -s $'\t' results/01_qc_raw/multiqc_raw_report_data/multiqc_general_stats.txt

echo; echo "########## 2. TRIMMED QC: new vs old run (SAME means the numbers on page 2 stay)"
diff -q old_run/02_trimmed/multiqc_trimmed_report_data/multiqc_general_stats.txt results/02_trimmed/multiqc_trimmed_report_data/multiqc_general_stats.txt && echo SAME
column -t -s $'\t' results/02_trimmed/multiqc_trimmed_report_data/multiqc_general_stats.txt

echo; echo "########## 3. STAR logs: new vs old run, time lines ignored"
for f in results/03_alignment/*.Log.final.out; do
  b=$(basename $f)
  if diff -q <(grep -v -E "Started|Finished|speed" old_run/03_alignment/$b) <(grep -v -E "Started|Finished|speed" $f) >/dev/null; then echo "$b SAME"; else echo "$b DIFFERENT"; fi
done
grep -E "Number of input reads|Uniquely mapped reads %|% of reads mapped to multiple loci|% of reads mapped to too many loci|% of reads unmapped" results/03_alignment/*.Log.final.out

echo; echo "########## 3. samtools stats and flagstat (MultiQC general stats)"
column -t -s $'\t' results/03_alignment/multiqc_alignment_report_data/multiqc_general_stats.txt

echo; echo "########## 4. featureCounts summary"
column -t results/04_counts/gene_counts.txt.summary
echo; echo "percentages of each sample (each category / all evaluated reads)"
awk -F'\t' 'NR==1{nc=NF; for(i=2;i<=NF;i++){n=$i; sub(/\.Aligned.*/,"",n); name[i]=n}; next}
{ for(i=2;i<=NF;i++){ v[$1,i]=$i; tot[i]+=$i } }
END{ printf "%-13s %12s %9s %9s %9s %9s %9s\n","Sample","Total","Assigned","Unmapped","Multi","NoFeat","Ambig";
 for(i=2;i<=nc;i++) printf "%-13s %12d %8.2f%% %8.2f%% %8.2f%% %8.2f%% %8.2f%%\n", name[i], tot[i], 100*v["Assigned",i]/tot[i], 100*v["Unassigned_Unmapped",i]/tot[i], 100*v["Unassigned_MultiMapping",i]/tot[i], 100*v["Unassigned_NoFeatures",i]/tot[i], 100*v["Unassigned_Ambiguity",i]/tot[i] }' results/04_counts/gene_counts.txt.summary
echo; echo "lines of the count matrix (genes = lines - 2)"
wc -l results/04_counts/gene_counts.txt
echo "sample names in the count matrix"
sed -n 2p results/04_counts/gene_counts.txt | cut -f7-

echo; echo "########## 5. DESeq2"
echo "genes in the results table (lines - 1):"; wc -l results/05_deseq2/star_featurecounts_results.csv
echo "significant genes (padj < 0.05), up and down:"
awk -F, 'NR>1{ if($3>0) up++; else down++ } END{print "total", NR-1, "up", up+0, "down", down+0}' results/05_deseq2/star_featurecounts_sig_results.csv
echo "top 10 significant genes:"; head -n 11 results/05_deseq2/star_featurecounts_sig_results.csv
echo; echo "CBF and COR genes (columns: gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj)"
echo "AT4G25490 CBF1, AT4G25470 CBF2, AT4G25480 CBF3, AT5G51990 CBF4, AT2G42540 COR15A, AT2G42530 COR15B, AT1G20440 COR47, AT5G52310 COR78, AT5G15960 KIN1, AT5G15970 COR6.6"
grep -E 'gene-(AT4G25490|AT4G25470|AT4G25480|AT5G51990|AT2G42540|AT2G42530|AT1G20440|AT5G52310|AT5G15960|AT5G15970)"' results/05_deseq2/star_featurecounts_results.csv

echo; echo "########## 6. Enrichment files"
wc -l results/06_enrichment/*.csv
} > $OUT 2>&1

echo "Done: $OUT"
