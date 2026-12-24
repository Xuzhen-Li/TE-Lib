# Chapter 11 Practical Workflow: End-to-End Transposable Element Analysis in the Grapevine Genome

![TE library workflow](../../figures/guide/te_workflow_v2.png)

*Figure: Seven-step workflow from per-haplotype EDTA runs to downstream analyses, marking which outputs qualify for `--curatedlib` or gene soft-masking (only curated libraries passing quality gates). Schematic drawn for this repository from the README workflow; editable SVG: [`te_workflow_v2.svg`](../../figures/guide/te_workflow_v2.svg).*

## 11.1 Data Preparation, Software Environment, and De Novo TE Annotation on a Single Genome

### 11.1.1 Acquiring Public Grapevine Reference Genomes, Integrity Checks, and Header Standardization

Inspect the input assembly before starting any TE annotation. Taking the cultivated grapevine (*Vitis vinifera*) reference accession PN40024 as an example, obtain the latest reference genome FASTA file from NCBI GenBank/RefSeq, Ensembl Plants, or a dedicated grapevine portal such as Grapedia. Typical choices include the PacBio HiFi telomere-to-telomere (T2T) gapless assembly (doi:10.1093/hr/uhad061) or the widely used 12X.v2 release, paired with its protein-coding gene annotation (GFF3) and coding sequence (CDS FASTA) files. Do not pass raw downloads straight to an annotation pipeline. Three basic quality-control and preprocessing steps come first.

Start with sequence statistics and assembly integrity. Use `seqkit`[待确认] or `samtools faidx`[待确认] to verify chromosome count, total length, N50, and the proportion of ambiguous `N` bases:

```bash
# 查看基因组序列基础统计信息
seqkit stats -a PN40024_T2T.fa

# 统计每条染色体的长度及N碱基数量
seqkit fx2tab -n -l -B N PN40024_T2T.fa | head -n 25
```

A high-quality haploid reference genome for cultivated grapevine spans roughly 480 to 500 Mb across 19 primary chromosomes (`chr01` to `chr19`), and the T2T assembly leaves almost no internal `N` gaps along these chromosomes (doi:10.1093/hr/uhad061). Watch closely for extraneous contigs. If the FASTA contains chloroplast or mitochondrial genomes, or large numbers of fragmented unplaced scaffolds shorter than 10 kb, remove the organellar sequences first. Organellar genomes lack canonical nuclear eukaryotic TEs, and their skewed GC/AT content or nuclear insertions (NUMTs and NUPTs) can distort de novo repeat clustering.

The second step standardizes FASTA headers. Many pipeline crashes trace back to malformed headers. Public FASTA files often carry long identifiers containing spaces, pipes (`|`), colons (`:`), parentheses, or commas, such as `>NC_012007.3 Vitis vinifera cultivar PN40024 chromosome 1, whole genome shotgun sequence`. Legacy engines inside TE pipelines (RepeatMasker, LTRharvest, BLAST, and internal Perl parsers) enforce strict limits on sequence ID length and characters. Spaces can truncate IDs and break coordinate matching downstream, while names longer than 15 to 20 characters can trigger formatting overflows. Before running any annotation tool, shorten chromosome identifiers across the genome FASTA and its matching GFF3 and CDS files to at most 15 characters consisting only of letters, digits, and `_` (such as `chr01` to `chr19`):

```bash
# 仅保留FASTA头文件第一个空格前的标识符，并检查是否有非法字符
awk '/^>/{print $1; next} {print}' PN40024_T2T.fa > PN40024.tmp.fa

# 若原始ID为NCBI登录号，可借助映射表（old_id \t new_id）批量替换为 chr01..chr19
seqkit replace -p '^(\S+)' -r '{kv}' -k chr_name_map.tsv PN40024.tmp.fa > PN40024.clean.fa

# 验证清理后的头文件格式并建立索引
grep '^>' PN40024.clean.fa
samtools faidx PN40024.clean.fa
```

Next, check soft-masked lowercase letters and line endings. Some public assemblies arrive pre-soft-masked with lowercase `a/t/c/g` bases or Windows line endings (`\r\n`). Convert the full genome to uppercase with a uniform line width (60 or 80 bp per line) so prior masking does not interfere with de novo discovery. Prepare a matching pure coding-sequence file (`PN40024.cds.fa`) retaining only the longest representative transcript per gene, which helps filter out misclassified host genes during library construction.

### 11.1.2 Software Deployment (Conda and Containers) and Compute Resource Allocation

The integrated TE annotation pipeline EDTA (doi:10.1186/s13059-019-1905-y) chains together dozens of underlying tools and libraries, including LTRharvest (doi:10.1186/1471-2105-9-18), LTR_FINDER (doi:10.1093/nar/gkm286), LTR_retriever (doi:10.1104/pp.17.01310), TIR-Learner, HelitronScanner, RepeatModeler (doi:10.1073/pnas.1921046117), RepeatMasker, Perl, Python, TensorFlow, and BLAST+. Compiling these dependencies manually from source rarely holds up. On Linux servers or high-performance computing (HPC) clusters, manual builds routinely break from Perl module mismatches, Python deep-learning dependency conflicts, or misconfigured RepeatMasker database paths.

Two deployment options remain stable and reproducible: container images (Singularity/Apptainer or Docker) and isolated Mamba/Conda environments. On shared academic HPC clusters, containers are the safer choice. Regular users seldom have root privileges for Docker, yet most clusters support Singularity or Apptainer. Pulling a prebuilt official EDTA container freezes every dependency inside a tested image and prevents drift across clusters:

```bash
# 拉取官方EDTA容器镜像（具体版本号可按需替换）
apptainer pull edta.sif docker://quay.io/biocontainers/edta:2.2.2--hdfd78af_0  # [待确认]

# 测试容器内EDTA及核心子工具是否正常调用
apptainer exec edta.sif EDTA.pl -h
apptainer exec edta.sif RepeatMasker -v
```

For local Linux workstations, an isolated environment works well. When debugging or extending scripts locally, create a dedicated environment with `mamba` (a fast C++ drop-in replacement for Conda) and never install EDTA into `base`:

```bash
# 创建名为edta的独立环境并安装EDTA及常用辅助工具
mamba create -n edta -c conda-forge -c bioconda edta bedtools seqkit samtools mafft
mamba activate edta
```

Estimate compute resources before submitting cluster jobs. For a ~500 Mb grapevine genome, sensible limits prevent out-of-memory (OOM) kills while avoiding unnecessary queue delays from over-requesting cores. A full EDTA run incorporating TIR-Learner and RepeatModeler typically peaks between 32 and 64 GB of RAM, so requesting 64 to 128 GB leaves safe headroom.

More CPU threads do not always run faster. With `--threads`, several internal Perl wrappers and single-genome LTRharvest stages run single-threaded or scale poorly, while RepeatMasker (RMBlast) and RepeatModeler often hit disk I/O bottlenecks past 32 to 40 threads. Allocating 16 to 32 CPU cores offers the best cost-performance balance for a single grapevine genome, completing a full run with `--sensitive 1` in roughly 6 to 18 hours depending on storage speed and CPU clock rate. Because whole-genome self-alignments and RepeatMasker searches generate heavy temporary output, keep at least 50 to 100 GB of free disk space in the working partition so the run does not abort near completion.

### 11.1.3 Running De Novo TE Annotation on Grapevine: Complete Command and Parameter Breakdown

Once the sequences and environment are ready, launch the run. Create a dedicated working directory and execute EDTA (doi:10.1186/s13059-019-1905-y) for end-to-end de novo TE annotation on the grapevine genome. The example below uses Apptainer; inside a Conda environment, omit the `apptainer exec edta.sif` prefix:

```bash
mkdir -p 01_edta_pn40024 && cd 01_edta_pn40024

apptainer exec ../edta.sif EDTA.pl \
  --genome ../PN40024.clean.fa \
  --species others \
  --step all \
  --cds ../PN40024.cds.fa \
  --sensitive 1 \
  --anno 1 \
  --evaluate 0 \
  --overwrite 0 \
  --threads 32 \
  > edta.run.log 2>&1
```

Understand what each core flag controls before launching. `--genome ../PN40024.clean.fa` supplies the cleaned grapevine FASTA with standardized headers. `--species others` sets the species model assisting TIR DNA transposon detection, where official options are `Rice`, `Maize`, or the default `others`; because grapevine is a woody dicot outside those two cereals, `others` applies the general plant recognition and filtering rules (doi:10.1186/s13059-019-1905-y). `--step all` executes every stage from raw structural prediction through cross-filtering, consensus library construction, and final genome annotation. If a cluster wall-time limit interrupts the run, resubmit with `--overwrite 0` so EDTA detects completed intermediate directories and resumes automatically; to rerun only one stage, switch `--step` to `filter`, `final`, or `anno`.

`--cds ../PN40024.cds.fa` performs essential host-gene purging. Given clean grapevine protein-coding sequences, EDTA runs BLAST during library construction to identify and purge segments of DNA transposons (DNA TEs) and unclassified repeats showing strong homology to host CDS, sharply cutting false calls on multicopy host families such as NLR resistance genes. By design, LTR, LINE, and SINE retrotransposon entries are retained in full. Check the input CDS file carefully before passing it in. If the CDS set itself contains many unmasked, spuriously predicted transposon pseudogenes, this filter will strip real DNA TE or unclassified repeat segments out of the library.

The remaining three flags govern sensitivity and output. As discussed in Section 7.2.1, default structural modules only detect LTR, TIR, and Helitron elements. Setting `--sensitive 1` instructs EDTA (doi:10.1186/s13059-019-1905-y) to run RepeatModeler (newer pipelines often pair this with RepeatModeler2, published in 2020, doi:10.1073/pnas.1921046117) on the structurally masked residual genome to recover non-LTR retrotransposons (LINEs and SINEs) and highly diverged ancient high-copy families; leave this set to `1` for a complete grapevine TE map. `--anno 1` automatically invokes RepeatMasker with the non-redundant consensus library to produce whole-genome homology annotations, merged coordinates, and summary tables. `--evaluate 0` skips the extra classification-consistency evaluation module, which is slow on large genomes and optional for routine runs; leave it set to `0` and evaluate the output independently with the quality-control scripts in Section 11.2.

### 11.1.4 Interpreting Core Outputs and Checking Common Errors or Anomalous Statistics

When `edta.run.log` reports completion with no fatal errors, several result files appear in the working directory. Five outputs matter most for downstream TE analysis and gene annotation:

1. `PN40024.clean.fa.mod.EDTA.TElib.fa` holds the non-redundant TE consensus library. This FASTA file stores filtered, dereplicated grapevine-specific TE consensus sequences with RepeatMasker-compatible `name#classification` headers (such as `TE_00001234#LTR/Gypsy`, `TE_00005678#DNA/DTC`, and `TE_00009012#MITE/DTH`), ready for manual curation, pangenome library merging, and uniform masking across other cultivars. It is the central output of the pipeline.
2. `PN40024.clean.fa.mod.EDTA.TEanno.gff3` provides the integrated whole-genome TE annotation. It merges intact structural copies and RepeatMasker homology fragments into unified GFF3 coordinates. Column 3 (`Feature`) records the TE class. Column 9 (`Attributes`) lists `ID`, `Name`, `Classification`, `Sequence_ontology`, `Identity` (similarity to the consensus), and `Method` (distinguishing `structural` detection from `homology` hits).
3. `PN40024.clean.fa.mod.EDTA.intact.gff3` contains only structurally intact TE copies. These entries preserve full LTR boundaries, target site duplications (TSDs), or intact TIR structures. For intact LTR elements, column 9 records `ltr_identity` (sequence identity between the 5'-LTR and 3'-LTR). Section 11.2.2 uses this file directly for insertion-age estimation.
4. `PN40024.clean.fa.mod.EDTA.TEanno.sum` summarizes whole-genome repeat composition by TE hierarchy. Across Class I orders (LTR Copia, Gypsy, and unknown) and Class II orders (TIR DTA, DTC, DTH, DTM, DTT, and Helitron), it reports copy count (`Count`), total masked bases (`bpMasked`), and genome fraction (`%masked`). Inspect this table first.
5. `PN40024.clean.fa.mod.MAKER.masked` is the default masked assembly, which is usually hard-masked. Modern gene predictors generally require soft-masked sequences. Before running tools such as BRAKER3, run `RepeatMasker -xsmall` separately using the curated `TElib.fa` to generate a soft-masked genome.

Do not copy numbers from `TEanno.sum` straight into a manuscript without auditing them first. Begin by checking the total repeat fraction. Cultivated grapevine (~500 Mb) typically carries 40% to 55% TEs[待确认]. If the masked total drops unexpectedly low (below 20%, for instance), the LTR branch or RepeatMasker likely crashed midway and left partial output; check `edta.run.log` immediately and confirm that `*.EDTA.raw/LTR/` contains a non-empty `*.LTRlib.fa`.

Check inflated categories next. As warned in Section 4.3.4, HelitronScanner produces high false-positive rates on complex plant genomes, whereas high-confidence Helitrons in grapevine normally account for only a few percent of the genome[待确认]. If Helitrons jump to 15% or above 20% in `TEanno.sum`, filtering has failed or spurious fragments have slipped through, requiring strict copy-number and CDS-contamination checks. Likewise, if `Unknown` entries exceed 20% of total TE bases, many repeats recovered by RepeatModeler under `--sensitive 1` still lack protein-domain classification and need secondary classification and curation in the next section.

## 11.2 TE Library Curation, Insertion-Age Estimation, and Chromosomal Distribution Visualization

### 11.2.1 Quality Control of Grapevine TE Annotations and Curation of High-Abundance Families

Automated TE output should never go straight into evolutionary analyses. Run three standard quality-control (QC) checks first: compute the LTR Assembly Index (LAI), inspect abnormal overlaps with coding exons, and upgrade or curate high-abundance unclassified families.

Step 1 computes the LTR Assembly Index (LAI). Using the intact LTR list (`*.pass.list`) generated by LTR_retriever inside `PN40024.clean.fa.mod.EDTA.raw/LTR/` together with the whole-genome RepeatMasker output (`*.out`), run `LAI` (doi:10.1093/nar/gky730) to score both the whole genome and individual chromosomes:

```bash
# 运行LAI评估葡萄基因组重复区组装与LTR注释完整性
LAI \
  -genome PN40024.clean.fa \
  -intact PN40024.clean.fa.mod.EDTA.raw/LTR/PN40024.clean.fa.mod.pass.list \
  -all PN40024.clean.fa.mod.EDTA.anno/PN40024.clean.fa.mod.out \
  -t 16
```

Scores are written to `*.out.LAI`. For a high-quality HiFi or T2T assembly of PN40024, the genome-wide adjusted LAI typically reaches reference or even gold quality ($\text{LAI} \ge 20$, doi:10.1093/nar/gky730; doi:10.1093/hr/uhad061). If sliding-window LAI plunges along part of a chromosome, inspect those coordinates for unclosed assembly gaps or ancient centromeric satellite arrays.

Step 2 checks overlaps between TE annotations and host coding exons. Intersect the TE GFF3 with high-confidence grapevine CDS exons using `bedtools`[待确认], then sum covered CDS bases per TE family to expose misclassified multicopy host genes such as NLR resistance loci:

```bash
# 从基因注释GFF3中提取CDS区间并合并重叠区域
awk '$3=="CDS"' PN40024.gene.gff3 | bedtools sort -i - | bedtools merge -i - > PN40024.cds.bed

# 计算每个转座子注释条目与宿主CDS的重叠长度
bedtools intersect -a PN40024.clean.fa.mod.EDTA.TEanno.gff3 -b PN40024.cds.bed -wo > te_cds_overlap.tsv

# 按转座子家族汇总与CDS重叠的总碱基数，排查排名前20的高风险污染家族
awk -F'\t' '{match($9, /Name=([^;]+)/, arr); cov[arr[1]] += $NF} END {for (k in cov) print k "\t" cov[k]}' te_cds_overlap.tsv | sort -k2,2nr | head -n 20
```

Screen the top 20 high-risk families next. Extract their sequences from `TElib.fa` and search them with `DIAMOND`[待确认] or `BLASTX` against a plant UniProt/Swiss-Prot database depleted of transposon proteins. Any family with strong hits to NB-ARC or LRR resistance domains, protein kinases, or transcription factors that also lacks canonical TE boundaries is host-gene contamination; record its ID on a blacklist and remove it from `TElib.fa`.

Step 3 upgrades high-abundance unclassified families. Rank every `Unknown` and `LTR/unknown` family in `TElib.fa` by its cumulative masked bases in `TEanno.gff3`, then scan at least the top 50 to 100 families with TEsorter[待确认] against the REXdb plant TE protein-domain database:

```bash
# 提取所有Unknown家族序列并用TEsorter进行植物转座子蛋白域精细分类
seqkit grep -r -p '#Unknown|LTR/unknown' PN40024.clean.fa.mod.EDTA.TElib.fa > unknown_te.fa
TEsorter unknown_te.fa -db rexdb-plant -p 16  # [待确认]
```

Families still left unclassified among the top contributors can be processed with semi-automated tools such as TEtrimmer[待确认] or standard manual curation. For manual curation, use `BLASTN` to retrieve up to 20 representative copies with $\ge 80\%$ identity from the grapevine genome, extend each copy by 1000 bp on both flanks, and align them with `mafft --auto`. Inspect the alignment visually for sharp conserved-to-random flanking boundaries and TSDs, while checking a self-alignment dotplot to discard tandem satellite repeats that form regular grid patterns. Re-mask the genome once curation is complete. Running `RepeatMasker -pa 32 -gff -xsmall -lib PN40024.TElib.curated.fa PN40024.clean.fa` with the upgraded library yields the final soft-masked annotation for downstream studies and gene prediction.

### 11.2.2 Estimating Intact LTR Insertion Ages (K2P Distance) and Plotting Burst Profiles

Historical amplification bursts of *Ty3/Gypsy* and *Ty1/Copia* superfamilies in grapevine are dated with the LTR molecular clock $T = K / (2r)$ derived in Section 6.1.1. Calculations start directly from LTR_retriever intact LTR output via reproducible scripts. Check the rate parameter before calculating ages.

Extract the exact 5'-LTR and 3'-LTR coordinates for each intact element from `*.pass.list` (or `intact.gff3`), retrieve both sequences with `bedtools getfasta`, and align each pair with `mafft`. Count the transition proportion $P$ and transversion proportion $Q$, then apply the Kimura two-parameter (K2P) formula to obtain evolutionary divergence $K$. LTR_retriever (doi:10.1104/pp.17.01310) already reports pairwise LTR identity and preliminary insertion ages inside `*.pass.list` under a default substitution rate. Do not adopt those default ages uncritically. Extract $K$ directly and recalculate insertion time with a neutral substitution rate $r$ appropriate for grapevine.

The adjustment reflects life-history differences between grasses and woody perennials. LTR_retriever defaults to a rate calibrated for annual grasses such as rice and maize ($r = 1.3 \times 10^{-8}$ substitutions per site per year). Grapevine is a long-lived woody perennial with a substantially lower annual neutral nucleotide substitution rate; published estimates for grapevine and woody angiosperms generally fall between $2.5 \times 10^{-9}$ and $7.0 \times 10^{-9}$ substitutions per site per year[待确认]. When publishing, state the chosen $r$ value and its source explicitly in the Methods section, or accompany the age plot with a raw divergence ($K$) distribution so results remain directly comparable across studies.

The R script below converts divergence to age and plots the distributions. It reads a prepared table of intact LTR divergences containing `Superfamily` and `K2P_distance`, converts ages to million years ago (Ma), and generates a kernel density plot for *Gypsy* and *Copia*:

```r
library(ggplot2)

# 读取每条完整LTR的K2P距离表（列：TE_ID, Superfamily, K2P）
ltr_df <- read.table("PN40024_intact_LTR_K2P.tsv", header = TRUE, sep = "\t")

# 仅保留明确分类的 Copia 与 Gypsy，并设定木本植物代表性中性替代率 r
r_vitis <- 5.0e-9  # 示例值，具体取值需结合文献核定 [待确认]
ltr_df <- subset(ltr_df, Superfamily %in% c("Copia", "Gypsy"))
ltr_df$Age_Ma <- (ltr_df$K2P / (2 * r_vitis)) / 1e6

# 绘制插入时间分布密度图
p_age <- ggplot(ltr_df, aes(x = Age_Ma, color = Superfamily, fill = Superfamily)) +
  geom_density(alpha = 0.25, linewidth = 0.9) +
  xlim(0, 10) +
  labs(
    x = "估算插入时间 (百万年前, Ma)",
    y = "完整LTR密度",
    title = "葡萄基因组完整 Copia 与 Gypsy 反转录转座子爆发年代分布"
  ) +
  theme_classic(base_size = 13)

ggsave("PN40024_LTR_insertion_age.pdf", p_age, width = 7, height = 4.5)
```

Read both tails of the resulting density curves with care. A sharp peak near $T \approx 0$ to $1\text{ Ma}$ indicates ongoing or recent amplification extending into late geological history, even past the last glacial period. Conversely, a steep drop toward zero beyond $5\text{ Ma}$ does not mean grapevine lacked TEs five million years ago; it reflects steady elimination of older intact copies through unequal homologous recombination (leaving solo-LTRs) and illegitimate recombination.

### 11.2.3 Sliding-Window Profiling (TE Density, Gene Density, and GC Content) and Chromosomal Visualization

Grapevine chromosomes show strong structural compartmentalization. As outlined in Sections 6.2.1 and 10.1.2, centromeric and pericentromeric regions are heavily enriched for *Gypsy* elements, whereas euchromatic arms carry high densities of genes and MITEs/DNA transposons. To verify this pattern genome-wide, partition the assembly into equal-width sliding windows and quantify GC content, gene density, and base-pair coverage for each major TE superfamily. Because individual grapevine chromosomes span roughly 15 to 35 Mb, window widths of 200 kb or 500 kb work well; set step size equal to window width (non-overlapping windows) for circular plots, or half the window width for smoothed heatmaps.

Window profiles require only three steps. Use `bedtools`[待确认] to tile the chromosomes, measure GC content, and compute merged coverage per feature class:

```bash
# 1. 基于染色体长度索引（仅保留19条主染色体）生成500 kb非重叠窗口
awk '$1 ~ /^chr/' PN40024.clean.fa.fai | cut -f1,2 > PN40024.chr.sizes
bedtools makewindows -g PN40024.chr.sizes -w 500000 > win500k.bed

# 2. 计算每个500 kb窗口的GC含量（第5列为pct_gc）
bedtools nuc -fi PN40024.clean.fa -bed win500k.bed | awk 'NR>1 {print $1"\t"$2"\t"$3"\t"$5}' > win500k_gc.tsv

# 3. 分别提取基因、Gypsy、Copia及DNA转座子区间，先merge去重叠再计算窗口覆盖占比
awk '$3=="gene"' PN40024.gene.gff3 | bedtools sort -i - | bedtools merge -i - > gene.merged.bed
grep 'LTR/Gypsy' PN40024.TEanno.curated.gff3 | bedtools sort -i - | bedtools merge -i - > gypsy.merged.bed
grep 'LTR/Copia' PN40024.TEanno.curated.gff3 | bedtools sort -i - | bedtools merge -i - > copia.merged.bed
grep -E 'DNA/|MITE/' PN40024.TEanno.curated.gff3 | bedtools sort -i - | bedtools merge -i - > dna_te.merged.bed

bedtools coverage -a win500k.bed -b gene.merged.bed | cut -f1,2,3,7 > win500k_gene_cov.tsv
bedtools coverage -a win500k.bed -b gypsy.merged.bed | cut -f1,2,3,7 > win500k_gypsy_cov.tsv
bedtools coverage -a win500k.bed -b copia.merged.bed | cut -f1,2,3,7 > win500k_copia_cov.tsv
bedtools coverage -a win500k.bed -b dna_te.merged.bed | cut -f1,2,3,7 > win500k_dna_cov.tsv
```

Always merge overlapping intervals before computing coverage. Running `bedtools merge` on each TE class BED file prior to `bedtools coverage` prevents nested or overlapping annotations from double-counting bases. Although column 7 of `bedtools coverage` computes union-based proportions internally, running `merge` beforehand speeds up computation and prevents downstream custom scripts from summing past 100%.

With the four standardized tables ready, build a circular genome plot (Circos plot) in R using `circlize`[待确认]. Arrange tracks from outside to inside: the 19 grapevine chromosome ideograms on the outermost track, followed inward by a gene-density heatmap, a *Gypsy* density line or area track, a *Copia* density track, a DNA transposon/MITE density track, and a GC-content curve at the center. The circular layout displays chromosomal partitioning clearly. Near the center of each chromosome, pericentromeric zones show minimal gene density paired with sharp *Gypsy* peaks, while chromosome arms exhibit parallel rises in gene content and compact DNA transposons.

### 11.2.4 Local TE Extraction and Structural Visualization at a Candidate Locus (*VvmybA*)

Genome-wide scans are usually followed by base-level locus inspection. Using the chromosome 2 berry-color locus *VvmybA1* examined in Section 10.2 (doi:10.1126/science.1095011), this workflow extracts TE annotations flanking a candidate gene and compares haplotype structures across berry-color phenotypes.

Step 1 isolates the local genomic window around the locus. Locate the coordinates of *VvmybA1*, extend 50 kb upstream and downstream, and extract the genes, TEs, and reference sequence within that interval:

```bash
# 假设已知VvmybA1在chr02上的坐标区间，向下游与上游各扩展50 kb形成目标BED区间
# （实际操作中应先用BLASTP或基因ID在PN40024.gene.gff3中精准检索VvmybA1的起止坐标）
echo -e "chr02\t14150000\t14260000" > vvmyba_locus.bed  # 示例坐标，需按所用组装版本核实 [待确认]

# 提取该局部区间内的所有基因模型与转座子注释
bedtools intersect -a PN40024.gene.gff3 -b vvmyba_locus.bed -wa > vvmyba_genes.gff3
bedtools intersect -a PN40024.TEanno.curated.gff3 -b vvmyba_locus.bed -wa > vvmyba_tes.gff3

# 提取该区间的参考基因组DNA序列（如白皮单倍型PN40024）
bedtools getfasta -fi PN40024.clean.fa -bed vvmyba_locus.bed -fo PN40024_vvmyba.fa
```

Step 2 aligns haplotypes across cultivars for structural comparison. PN40024 derives from a selfed Pinot Noir line and carries a full-length *Gret1* insertion in the *VvmybA1* promoter, producing the white-berry allele structure. Given the homologous region FASTA (`RedGrape_vvmyba.fa`) from a functional red-berry haplotype lacking *Gret1* or a pink bud-sport haplotype retaining a *Gret1* solo-LTR, perform a local alignment with `minimap2`[待确认]:

```bash
# 使用minimap2进行两个单倍型局部基因座的精确比对，输出PAF格式
minimap2 -cx asm5 --eqx PN40024_vvmyba.fa RedGrape_vvmyba.fa > vvmyba_hap_align.paf
```

Load `vvmyba_genes.gff3`, `vvmyba_tes.gff3`, and `vvmyba_hap_align.paf` into the R package `gggenomes`[待确认] (or Python `pyGenomeViz`) to draw a local microsynteny figure. Two parallel haplotype tracks display the comparison cleanly. Exons and introns of *VvmybA1* align across both tracks, while the white-berry promoter carries a ~10 kb *Gret1* (`LTR/Gypsy`) insertion where synteny ribbons split cleanly and close tight against the 5 bp TSD.

## 11.3 Population Resequencing TIP Discovery and Candidate Functional Locus Screening in Grapevine

### 11.3.1 Short-Read QC, Reference Alignment, and TIP Calling in Grapevine Populations

Sections 11.1 and 11.2 produced a decontaminated, manually refined TE consensus library (`PN40024.TElib.curated.fa`) and whole-genome TE annotation (`PN40024.TEanno.curated.gff3`) for PN40024. This section scales the workflow to a population panel. Using public short-read whole-genome resequencing datasets from cultivated Eurasian and wild grapevines (such as paired-end Illumina reads from NCBI SRA or ENA), we walk from raw FASTQ files to population-wide transposable element insertion polymorphism (TIP) calls.

Screen sample sequencing depth before starting. As noted in Section 8.1.4, cultivated grapevine is a highly heterozygous diploid; reliably capturing bidirectional discordant read pairs (DRPs) and split reads (SRs) at heterozygous sites (`0/1`) calls for samples sequenced to at least 15x to 20x average depth with 150 bp paired-end reads (PE150).

Step 1 trims adapters and filters low-quality reads. Run `fastp`[待确认] on each sample's paired-end FASTQ files for automatic adapter removal, Q20 quality trimming, and short-read filtering:

```bash
# 对单个样本（以 sample01 为例）执行双端测序质控
fastp \
  -i raw_data/sample01_R1.fastq.gz \
  -I raw_data/sample01_R2.fastq.gz \
  -o clean_data/sample01_R1.clean.fq.gz \
  -O clean_data/sample01_R2.clean.fq.gz \
  --detect_adapter_for_pe \
  -q 20 -u 30 -l 50 \
  -w 8 \
  -h qc_reports/sample01.fastp.html \
  -j qc_reports/sample01.fastp.json
```

Step 2 handles reference alignment, sorting, and PCR duplicate marking. Align cleaned reads to `PN40024.clean.fa` using `bwa mem`[待确认], paying strict attention to two details. First, attach a standard read group tag with `-R` so downstream population tools track sample identities cleanly. Second, mark and remove PCR duplicates with `samtools markdup`[待确认] (or Picard MarkDuplicates) immediately after sorting. Without deduplication, a single spuriously mapped read amplified into 10 identical PCR copies looks like a strong DRP or SR cluster to TIP callers, inflating false-positive insertion calls:

```bash
# 提前为参考基因组建立BWA索引（仅需运行一次）
bwa index PN40024.clean.fa

# 双端比对、修正配对信息、坐标排序并标记PCR重复
bwa mem -t 16 -M \
  -R "@RG\tID:sample01\tSM:sample01\tPL:ILLUMINA" \
  PN40024.clean.fa \
  clean_data/sample01_R1.clean.fq.gz \
  clean_data/sample01_R2.clean.fq.gz \
  | samtools fixmate -m -@ 4 - - \
  | samtools sort -@ 8 -o bam/sample01.sorted.bam -

samtools markdup -@ 8 -r bam/sample01.sorted.bam bam/sample01.dedup.bam
samtools index bam/sample01.dedup.bam
```

Step 3 calls non-reference insertions and reference absences. In plant resequencing panels, TEMP2[待确认] (alongside MELT or TEPID) balances runtime efficiency with false-positive control. Before running TEMP2, convert the curated `PN40024.TEanno.curated.gff3` from Section 11.2 into a 6-column BED file (`chr, start, end, family_name, score, strand`), confirming that column 4 family names match sequence IDs in `PN40024.TElib.curated.fa` exactly. Invoke the insertion and absence modules separately to detect both non-reference insertions (non-reference TIPs) and reference absences (reference TIPs).

Watch the flag differences between the two modules. In `TEMP2 insertion`, pass the TE consensus library with uppercase `-R`, since lowercase `-r` designates the paired-end read2 FASTQ file in the official script. Before invoking `TEMP2 absence`, convert the reference FASTA to 2bit format (such as `PN40024.clean.2bit`) and pass it via the required `-t` flag; also drop `-p`, which `TEMP2 absence` does not support:

```bash
# 1. 检测非参考转座子插入（使用TEMP2 insertion模块）
TEMP2 insertion \
  -i bam/sample01.dedup.bam \
  -g PN40024.clean.fa \
  -R PN40024.TElib.curated.fa \
  -t PN40024.TEanno.curated.bed \
  -o temp2_out/sample01 \
  -p sample01 \
  -c 16  # [待确认]

# 2. 检测参考基因组转座子缺失（使用TEMP2 absence模块；需提供参考基因组2bit文件）
TEMP2 absence \
  -i bam/sample01.dedup.bam \
  -r PN40024.TEanno.curated.bed \
  -t PN40024.clean.2bit \
  -o temp2_out/sample01 \
  -c 16  # [待确认]
```

Projects spanning hundreds or thousands of accessions require parallel execution. Wrap the QC, alignment, and per-sample TEMP2 steps into a cluster job-array script (such as a Slurm job array) to process all samples concurrently.

### 11.3.2 Population-Level Merging, Multi-Dimensional Filtering, and Standard VCF Genotype Matrix Construction

Once per-sample calling finishes, every accession yields separate non-reference insertion and reference absence lists. Population-level integration comes next. Breakpoints from hundreds of independent samples must be merged into a unified polymorphic locus set, passed through multi-dimensional QC filters, and formatted into a standard VCF genotype matrix for population genetics and TE-GWAS.

Step 1 clusters breakpoints across samples into shared loci. Because library insert sizes and local depth fluctuate slightly among accessions, the same true non-reference insertion might report at `chr02:14201050` in sample A, `chr02:14201058` in sample B (SR precision), or `chr02:14201180` (DRP precision only). Merging requires both a distance window and family consistency: collapse candidate events within ±20 to ±50 bp when exact SR breakpoints exist, or within ±200 to ±500 bp for DRP-only calls, provided they share the same TE family (or superfamily) and insertion strand. Reference absences merge even more cleanly, because every sample shares the same `PN40024.TEanno.curated.bed` reference coordinates and aligns directly by unique reference TE ID.

Step 2 applies locus-level and sample-level QC filters. Raw merged tables contain sequencing noise and alignment artifacts, so apply five sequential filters:

1. Filter low read support and one-sided ambiguous calls. At the per-sample level, drop low-confidence calls backed by very few reads (such as total supporting reads $< 3$ or $< 5$). Across the population, prioritize loci showing bidirectional (5' and 3') DRP support (such as TEMP2 `1p1` calls) or exact SR soft-clipped breakpoints in at least some positive samples, discarding isolated false positives backed only by one-sided (`2p`) signals with no SR support anywhere in the cohort.
2. Re-genotype raw BAMs to separate `0/0` from `./.`. As emphasized in Section 8.1.4, never code an uncalled sample blindly as homozygous reference (`0/0`). For every merged TIP locus, inspect each sample's BAM directly with a script or genotyping module to count spanning reference-supporting reads and alternate-supporting reads. Assign missing (`./.`) when total effective depth is too low (e.g., $< 5\times$) or mapping quality is poor (mean $\text{MAPQ} < 20$); assign homozygous reference (`0/0`) when reference support is ample and alternate support is zero; assign heterozygous (`0/1`) when both pass thresholds and the alternate read fraction falls between 0.15 and 0.80 (accounting for short-read reference bias); and assign homozygous alternate (`1/1`) when alternate support is ample with virtually no spanning reference reads (alternate fraction $> 0.80$ or $> 0.85$).
3. Remove high-missingness loci. Discard sites with genotype missing rates exceeding 10% or 20% across the cohort (`--max-missing 0.8` or `0.9`), which generally fall inside repetitive blind spots or locally collapsed assembly segments.
4. Match minor allele frequency (MAF) filtering to downstream goals. For population structure, $F_{ST}$ scans, or TE-GWAS, filter out singletons and ultra-rare insertions with `--maf 0.05` (or `--maf 0.02` in large cohorts). If the downstream goal is constructing an unfolded site frequency spectrum (uSFS) or computing Tajima's $D$ to test purifying selection, skip MAF filtering entirely so singletons and rare variants stay intact.
5. Strip aberrant heterozygosity and record variant polarity. Remove sites typed as `0/1` in more than 95% of individuals, a classic signature of collapsed paralogous segmental duplications. Tag every record in the VCF `INFO` field as either `NONREF` (non-reference insertion) or `REFABS` (reference absence) to support stratified reference-bias checks as described in Section 8.2.4.

Export the filtered cohort as a standard VCF file. Saving the finalized calls to `grape_pop_TIPs.filtered.vcf.gz` enables direct input to `vcftools`, `bcftools`, `plink`, EMMAX, and GEMMA for population genetics and GWAS.

### 11.3.3 Genomic Feature Annotation of Polymorphic TIPs and Screening for Differentiated Candidate Loci

With a clean genotype matrix in hand, screen for functional candidates. Among thousands of polymorphic insertions, focus on variants overlapping regulatory or coding elements of key genes that also diverge sharply in frequency between geographic groups or phenotypic classes (such as red- versus white-berry cultivars, or wild versus cultivated grapevines). Screening proceeds in two steps.

Step 1 annotates insertion positions against gene structure. Using `bedtools`[待确认], partition `PN40024.gene.gff3` into mutually exclusive genomic compartments ranked by expected functional impact: exons (`Exon/CDS`), introns (`Intron`), promoters (`Promoter`, conventionally 2 kb upstream of the transcription start site, TSS), downstream regulatory regions (`Downstream`, 2 kb past the termination site), and distal intergenic space (`Intergenic`). Intersect population TIP coordinates with these intervals to assign each TIP a genomic class and nearest gene ID:

```bash
# 提取葡萄基因坐标并生成上游2 kb启动子区BED（注意区分正负链方向）
awk -F'\t' '$3=="gene" {
  if ($7=="+") { s = ($4-2001 > 0 ? $4-2001 : 0); e = $4-1; }
  else         { s = $5; e = $5+2000; }
  match($9, /ID=([^;]+)/, id);
  print $1"\t"s"\t"e"\t"id[1]"\t.\t"$7
}' PN40024.gene.gff3 | bedtools sort -i - > PN40024.promoter2k.bed

# 将群体TIPs断点BED文件与启动子区、外显子区分别取交集，关联目标基因
bedtools intersect -a grape_pop_TIPs.bed -b PN40024.promoter2k.bed -wa -wb > TIPs_in_promoter.tsv
bedtools intersect -a grape_pop_TIPs.bed -b PN40024.cds.bed -wa -wb > TIPs_in_cds.tsv
```

Step 2 quantifies differentiation between populations or phenotype groups. To screen candidate TIPs associated with a trait (such as red cultivars in `red_cultivars.txt` versus white cultivars in `white_cultivars.txt`) or domestication (wild `sylvestris.txt` versus cultivated `vinifera.txt`), run `vcftools`[待确认] to calculate per-site Weir-Cockerham $F_{ST}$ and group allele frequency differences ($\Delta \text{AF}$):

```bash
# 计算红皮葡萄组与白皮葡萄组在每个TIP位点上的单点Fst
vcftools \
  --gzvcf grape_pop_TIPs.filtered.vcf.gz \
  --weir-fst-pop red_cultivars.txt \
  --weir-fst-pop white_cultivars.txt \
  --out red_vs_white_TIP_fst

# 分别计算两组在每个TIP位点上的等位基因频率
vcftools --gzvcf grape_pop_TIPs.filtered.vcf.gz --keep red_cultivars.txt --freq2 --out red_freq
vcftools --gzvcf grape_pop_TIPs.filtered.vcf.gz --keep white_cultivars.txt --freq2 --out white_freq
```

Combine per-site $F_{ST}$, $\Delta \text{AF}$, and gene-location annotations in R or Python to narrow the candidate list. Apply a strict empirical cutoff first (for example, the top 1% of genome-wide $F_{ST}$ paired with $\vert{}\Delta \text{AF}\vert{} \ge 0.5$), prioritize highly differentiated TIPs inside promoters, exons, or first introns, and narrow further with target-gene functional annotations such as GO/KEGG enrichment or known pathways. Known loci offer a quick sanity check. In red- versus white-berry comparisons, the *Gret1* reference absence/insertion polymorphism in the chromosome 2 *VvmybA1* promoter (doi:10.1126/science.1095011) typically ranks near the top of the genome-wide $F_{ST}$ distribution, providing a reliable positive control for pipeline sensitivity and accuracy.

### 11.3.4 Manual Read-Level Verification of Candidate TIPs in IGV and False-Positive Exclusion

Never skip manual verification before wet-lab validation. Regardless of how impressive an automated $P$ value or $F_{ST}$ looks, inspect raw read evidence in a genome browser such as IGV (Integrative Genomics Viewer)[待确认] before putting a candidate TIP into publication claims or committing to PCR and gene-editing experiments. Examining raw BAM alignments visually catches complex artifacts in seconds that automated callers miss.

Step 1 loads the tracks and configures display options. Open the IGV desktop client and load four file types: the indexed reference genome (`PN40024.clean.fa` with `.fai`), the gene annotation (`PN40024.gene.gff3`), the curated TE annotation (`PN40024.TEanno.curated.gff3`), and deduplicated alignments (`*.dedup.bam` with `.bai`) from 3 to 5 representative samples per differentiated group (such as 3 positive carriers typed `1/1` or `0/1` stacked above 3 negative controls typed `0/0`).

Adjust three BAM display settings next. Right-click the BAM track and enable `View as pairs` so abnormal pair spans stand out. Select `Color alignments by -> insert size and pair orientation`, coloring normal pairs gray, abnormally large insert spans red, and inter-chromosomal mates by target chromosome. Finally, enable `Show soft-clipped bases` in IGV preferences so split reads spanning breakpoints display colored mismatched bases at their clipped ends.

Step 2 checks read signatures of true-positive TIPs. Navigate to a 1 to 2 kb window centered on the candidate site and evaluate non-reference insertions (Non-reference TIPs) first. At the exact single-base breakpoint, negative controls (`0/0`) show smooth, continuous gray coverage. Positive samples (`1/1` or `0/1`) exhibit a vertical soft-clipped boundary (soft-clipped cliff), with left-flanking reads clipped cleanly on the right and right-flanking reads clipped cleanly on the left; zooming to single-base resolution reveals a 2 to 9 bp TSD overlap (5 bp for LTRs) between the two clipped edges. Within 300 to 500 bp upstream of the break sits a cluster of rightward (`+`) colored discordant reads whose mates map to homologous TE copies on other chromosomes, mirrored by a leftward (`-`) cluster downstream. Background depth remains steady across the window, and anchored reads appear solid-filled, confirming unique mapping ($\text{MAPQ} > 0$).

Reference absences produce equally clear signatures. For a true reference absence (Reference TIP), inspect the full span of the annotated reference element (such as *Gret1*). In homozygous absence samples (`1/1`), the coverage track drops steeply to zero across the entire TE interior, whereas heterozygous absences (`0/1`) drop cleanly to half the flanking depth. Paired reads bridging the left and right element boundaries display red connecting lines reflecting oversized insert spans across the missing TE, accompanied by clean deletion split reads at the exact 5' and 3' ends.

Step 3 screens out four common false-positive patterns. Discard any candidate site that exhibits one of these visual anomalies in IGV:

1. Spiking local coverage depth. Background read depth jumps abruptly to 3x, 5x, or over 10x the genome-wide mean, packed with noisy heterozygous SNPs. This signals collapsed tandem or segmental duplications in the reference assembly, where paralogous mismapping mimics a TIP.
2. Hollow white supporting reads. In IGV, multi-mapped reads lacking unique placement ($\text{MAPQ} = 0$) render as hollow white outlines. When the DRPs or SRs backing a candidate insertion are nearly all hollow white, the site lies in a repetitive blind spot and read assignment cannot be trusted.
3. Disordered soft-clipping without TSD alignment. Genuine insertion clips align to one exact base position. Clips scattered across tens of base pairs whose clipped tails consist of homopolymers or simple repeats (such as `AAAAAAA...` or `ATATAT...`) point to microsatellite length variation or read-end quality decay, not a TE insertion.
4. Noisy depth inside an apparent reference absence. Instead of a sharp coverage drop across the annotated element, depth fluctuates erratically with abundant hollow white reads and dense mismatches. In divergent wild grapevine accessions, this usually indicates sequence divergence from the reference preventing short-read alignment, not a true TE absence, matching the mapping-decay artifact described in Section 8.2.4.

## References

- doi:10.1093/hr/uhad061
- doi:10.1186/s13059-019-1905-y
- doi:10.1186/1471-2105-9-18
- doi:10.1093/nar/gkm286
- doi:10.1104/pp.17.01310
- doi:10.1073/pnas.1921046117
- doi:10.1093/nar/gky730
- doi:10.1126/science.1095011

---

## Additional Figures (Open Sources and Mechanism Schematics)

![OA ch11 avena centromere 2026 fig1 centromeric ltr distribution age](../figures/external_20261224/OA_ch11_avena_centromere_2026_fig1_centromeric_ltr_distribution_age.png)

*Fig. 1。原图注开头：Distribution of centromere specific retrotransposons in A. sativa OT3098. from Wehrkamp CM, Heuberger M, Wicker T. Genome Biol 2026. DOI: https://doi.org/10.1186/s13059-026-04127-6 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC13270711/ (CC BY 4.0).*
Source: Wehrkamp CM, Heuberger M, Wicker T. Genome Biol 2026. DOI: https://doi.org/10.1186/s13059-026-04127-6 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC13270711/ (Fig. 1。原图注开头：Distribution of centromere specific retrotransposons in A. sativa OT3098.); License: CC BY 4.0.

![OA ch11 majec 2026 fig2 tetranscripts telescope concordance](../figures/external_20261224/OA_ch11_majec_2026_fig2_tetranscripts_telescope_concordance.png)

*Figure 2。原图注开头：Mechanistically distinct gene-aware TE quantification platforms agree and contrast with TE-only feature space quantification. from Lim TY, Firestone AJ. Bioinformatics 2026. DOI: https://doi.org/10.1093/bioinformatics/btag737 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC13676384/ (CC BY 4.0).*
Source: Lim TY, Firestone AJ. Bioinformatics 2026. DOI: https://doi.org/10.1093/bioinformatics/btag737 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC13676384/ (Figure 2。原图注开头：Mechanistically distinct gene-aware TE quantification platforms agree and contrast with TE-only feature space quantification.); License: CC BY 4.0.

![OA ch11 scte 2021 fig4 tabula muris celltype TE umap](../figures/external_20261224/OA_ch11_scte_2021_fig4_tabula_muris_celltype_TE_umap.png)

*Fig. 4。原图注开头：Class-specific expression of TEs in somatic cells. from He J, Babarinde IA, Sun L, Xu S, Chen R, Shi J, Wei Y, Li Y, Ma G, Zhuang Q, Hutchins AP, Chen J. Nat Commun 2021. DOI: https://doi.org/10.1038/s41467-021-21808-x ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC7935913/ (CC BY 4.0).*
Source: He J, Babarinde IA, Sun L, Xu S, Chen R, Shi J, Wei Y, Li Y, Ma G, Zhuang Q, Hutchins AP, Chen J. Nat Commun 2021. DOI: https://doi.org/10.1038/s41467-021-21808-x ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC7935913/ (Fig. 4。原图注开头：Class-specific expression of TEs in somatic cells.); License: CC BY 4.0.

![OA ch11 solote 2022 fig4 2cell stage TE umap heatmap](../figures/external_20261224/OA_ch11_solote_2022_fig4_2cell_stage_TE_umap_heatmap.png)

*Fig. 4。原图注开头：SoloTE analysis results during the murine embryonic 2-cell stage. from Rodríguez-Quiroz R, Valdebenito-Maturana B. Commun Biol 2022. DOI: https://doi.org/10.1038/s42003-022-04020-5 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC9537157/ (CC BY 4.0).*
Source: Rodríguez-Quiroz R, Valdebenito-Maturana B. Commun Biol 2022. DOI: https://doi.org/10.1038/s42003-022-04020-5 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC9537157/ (Fig. 4。原图注开头：SoloTE analysis results during the murine embryonic 2-cell stage.); License: CC BY 4.0.

![P ch07 noirlab server racks](../figures/external_20261224/P_ch07_noirlab_server_racks.jpg)

*Server racks in the NOIRLab Headquarters computer server room, Tucson, Arizona. Photo: NOIRLab/NSF/AURA/T. Slovinský, CC BY 4.0, via Wikimedia Commons.*
Source: [File:NOIRLab HQ Server Racks (6V6A0395-CC).jpg](https://commons.wikimedia.org/wiki/File:NOIRLab_HQ_Server_Racks_(6V6A0395-CC).jpg); License: CC BY 4.0.

