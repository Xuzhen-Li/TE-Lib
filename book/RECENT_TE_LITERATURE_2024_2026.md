# TE-Lib 第 3–12 章：2024–2026 转座子新文献与数据简报

- 更新日期：2026-12-24
- 用途：汇集 2024–2026 年转座子（TE）领域经 Crossref 核验的 39 篇代表性新文献、工具进展与关键数据，配套第 3–12 章阅读与查阅。
- 核对方法：每条 DOI 都先用 Europe PMC 检索拿到题名、作者、期刊、年份和 PMCID，再用 Crossref API（api.crossref.org/works/<DOI>）复核年份、第一作者、期刊和题名。许可一栏取自 PMC 全文 XML 里的 `<license>` 标签（panHiTE 的 XML 取不到，改看 PMC 网页），只写实际看到的许可。
- 数字来源：摘要或正文原句，均为本次实际读到的内容。没有核对到的数字一律不写。
- 「书中现状」一栏：在 TE-Lib `main`（`9ed669d`）的 `book/` 目录里查该 DOI 或工具名是否已经出现。
- 配图许可提醒：下文标了 CC BY-NC-ND / CC BY-NC 的论文可以引用文字和数字，但**不能**把它们的图放进 CC BY 4.0 的仓库。

## 一、TE 注释、文库构建与基准（第 7、11、12 章，附录 B）

### 1. HiTE（2024）
- Hu K, Ni P, Xu M, et al. (2024). HiTE: a fast and accurate dynamic boundary adjustment approach for full-length transposable element detection and annotation. *Nature Communications*. doi:10.1038/s41467-024-49912-8（PMC11219922，CC BY 4.0）
- 要点：
  1. 用「动态边界调整」找全长 TE，分粗边界（coarse-grained）和细边界（fine-grained）两步；细边界模块针对 TIR、Helitron 和非 LTR 元件。
  2. 评估时用了两个「perfect」定义：粗定义为长度覆盖 >95%，精确定义为长度覆盖 >99%。对比对象包括 RepeatScout、EDTA、RepeatModeler2 和 Earl Grey。
  3. HiTE 在水稻中找回了 *Ghd2* 基因 3'-UTR 里一个 stowaway 类 MITE，前人报道它起翻译抑制子的作用。
- 书中现状：书里没有提到 HiTE。→ 可补进 7.1.2 / 7.2，并配 HiTE Fig. 1（流程图）和 Fig. 2（基准比较）。

### 2. Earl Grey（2024）
- Baril T, Galbraith J, Hayward A (2024). Earl Grey: A Fully Automated User-Friendly Transposable Element Annotation and Analysis Pipeline. *Molecular Biology and Evolution* 41(4):msae068. doi:10.1093/molbev/msae068（PMC11003543，CC BY 4.0）
- 要点：
  1. 针对两个常见问题：注释碎片化和重叠导致 TE 数量与覆盖度估计出错；一致性序列只覆盖真实 TE 长度的一小段，两端缺失。
  2. 在模拟基因组上，Earl Grey 生成的一致性序列有 88.50%（454/513）长度落在真实 TE 长度的 95%–105% 之间；RepeatModeler2 为 21.72%（111/511），EDTA 为 4.49%（23/512）。
  3. 流程全自动，会直接输出可发表的汇总图，包括各类 TE 占比饼图和 Kimura 距离重复景观图（Fig. 2）。
- 书中现状：第 6、7 章和附录 B 已提到 Earl Grey，`figures/guide/published/` 里已有它的 Fig. 1 和 Fig. 2（750×868 的低分辨率版）。
- 相关预印本：Baril T, Feurtey A, Croll D (2026). Earl Grey ParTEA（bioRxiv, doi:10.64898/2026.11.04.764261），附录 B 已收录。

### 3. MCHelper（2024）
- Orozco-Arias S, Sierra P, Durbin R, González J (2024). MCHelper automatically curates transposable element libraries across eukaryotic species. *Genome Research*. doi:10.1101/gr.278821.123（PMC11694758，CC BY 4.0）
- 要点：
  1. 把人工精修 TE 文库的步骤自动化，输入可以是 RepeatModeler2、EDTA 或 REPET 产出的一致性文库。
  2. 在果蝇、水稻、冠小嘴乌鸦、斑马鱼、玉米和人 6 个基因组上测试：一致性序列数量最多减少 65%，假阳性序列最多减少 11.4%，「unclassified/unknown」一致性序列最多减少约 48%。
  3. 全基因组注释也有改善，得到的插入更长、更少碎片化。
- 书中现状：第 7、12 章提到过 MCHelper，但没有配它的输出图。

### 4. TEtrimmer（2025）
- Qian J, Xue H, Ou S, et al. (2025). TEtrimmer: a tool to automate the manual curation of transposable elements. *Nature Communications*. doi:10.1038/s41467-025-63889-y（PMC12462492，CC BY 4.0）
- 要点：
  1. 结合系统发育树和机器学习聚类方法 DBSCAN，把同一 MSA 里的不同 TE 亚型分开。
  2. 用滑动窗口去掉 MSA 两端保守性差的区域，也就是修边界。
  3. 每个 TE 都会生成一组报告图（MSA 边界、BLASTN 分歧图、自点阵图、ORF/PFAM 结构域图），并带图形界面。在 6 个真核生物基因组和 3 个模拟基因组上，它找到的完整 TE 都多于 EDTA 和 RepeatModeler2。
- 书中现状：第 7、11、12 章和附录 B 已提到。注意：TEtrimmer 的 Fig. 6 和 Fig. 8 含第三方图标（图注里有声明），不建议直接转载；Fig. 4 的报告图没有这个问题。

### 5. panEDTA（2024）
- Ou S, Scheben A, Collins T, et al. (2024). Differences in activity and stability drive transposable element variation in tropical and temperate maize. *Genome Research*. doi:10.1101/gr.278131.123（PMC11444183，**CC BY-NC 4.0，图不可转载**）
- 要点：
  1. 提出 panEDTA，在泛基因组层面做 TE 从头注释，并对 26 个高质量玉米基因组生成统一的 TE 注释。
  2. 热带玉米每个基因组平均比温带玉米多 35.1 Mb TE 序列，差异主要由 216 个 TE 家族（多为 LTR 反转录转座子）造成。
  3. 差异中 64.7% 来自热带玉米里年轻、甲基化低、表达较高的 LTR 家族；18.5% 来自温带玉米中被清除或丢失的 LTR 家族。年轻 LTR 家族在拷贝数可变的 NLR 抗病基因簇附近富集。
- 书中现状：7.3.4 已以 panEDTA 为例讲泛基因组联合注释，但该处标了 [待确认]，可以补上这条 DOI。

### 6. panHiTE（2026）
- Hu K, Xu M, Ding L, et al. (2026). panHiTE: A comprehensive and accurate pipeline for TE detection in large-scale population genomes. *Plant Communications*. doi:10.1016/j.xplc.2025.101669（PMC12983257，**CC BY-NC-ND 4.0，图不可转载**）
- 要点：
  1. 维护一个动态更新的全局 TE 文库，避免重复检测已找到的元件，因此能处理 15 Gb 的小麦基因组。
  2. 把候选元件在群体的多个基因组里重新比对，找回单个基因组里容易漏掉的低拷贝 TE，并重建全长序列。
  3. 在 26 个玉米基因组上，文库序列数减少 50% 以上，Perfect TE 数量翻倍；在 32 个拟南芥材料中找到 85 个与 TE 相关的差异表达位点（TIDEL）。
- 书中现状：书里没有提到。

### 7. EDTA-GUI（2026）
- Costa MFS, et al. (2026). EDTA-GUI: a plant-optimized graphical implementation of the EDTA pipeline enabling lineage-level classification and analysis. *BMC Genomics*. doi:10.1186/s12864-026-12588-z（PMC12924346，**CC BY-NC-ND 4.0**）
- 要点：给 EDTA 加上图形界面和面向植物的参数（按基因组大小调整、谱系级别分类、非自主元件细分），并发布了 75 个植物和藻类基因组的注释库 AnnoTEP-DB。
- 书中现状：已在书中出现。

### 8. EDTA v2（2026，预印本）
- EDTA v2: enabling scalable TE annotation in animal genomes. bioRxiv 2026, doi:10.64898/2026.07.01.735963（预印本，未经同行评审）
- 只在 Europe PMC 看到题名，没有读全文，暂不引用具体结论。

### 9. Dfam 与 Repbase 合并（2026）
- Kojima KK, Smit AFA, Bao W, et al. (2026). Unifying Repbase and Dfam: a new open foundation for transposable element research. *Mobile DNA*. doi:10.1186/s13100-026-00409-9（PMC13296103，CC BY 4.0）
- 要点：Repbase 全部以 CC0（公有领域）发布，Repbase 核心注释团队加入 Dfam 项目，两库合并为一个完全开放的 TE 注释资源。
- 相关预印本：Updated Transposable Element Libraries for *Drosophila melanogaster* in Dfam 4.0（2026, doi:10.64898/2026.09.13.751287）。
- 书中现状：书里多处提到 Dfam，但还没有写这次合并。→ 适合补进第 7 章或附录 B。

### 10. TE_Bench（2026）
- Kania HP, Seifert SA, Yoder AD (2026). TE_Bench: a foundational benchmarking workflow for transposable element annotation pipelines. *Mobile DNA*. doi:10.1186/s13100-026-00405-z（PMC13656589，**CC BY-NC-ND 4.0**）
- 要点：基于 Snakemake 的 TE 注释基准流程，既能模拟带人工演化 TE 的序列，也能用真实数据。作者用它比较了 EDTA、RepeatModeler2 和 Earl Grey，结论是在默认参数下 RepeatModeler2 和 Earl Grey 表现相近，都优于 EDTA。
- 书中现状：书里没有提到。→ 适合 7.3.2（注释质量评估）和 12.2.4（基准测试规范）。

### 11. ColabCuraTE（2025）
- Travers SL, et al. (2025). ColabCuraTE: an easy-to-use, web-based pipeline for the manual curation of transposable elements. *Mobile DNA*. doi:10.1186/s13100-025-00389-2（PMC12801901，**CC BY-NC-ND 4.0**）
- 要点：在 Google Colab 上运行的网页版人工精修流程，不用本地安装。

### 12. DeepHel（2026），Helitron 注释
- Liu Y, Xu M, Wang ... (2026). DeepHel: improving the accuracy and completeness of Helitron annotation with a multistage deep learning framework. *Bioinformatics*. doi:10.1093/bioinformatics/btag817（PMC13787857，CC BY 4.0）
- 要点：分四步做 Helitron 注释（候选识别、完整元件识别、边界精修、分类），之后去掉嵌套插入；能同时处理 HLE1 和 HLE2。在 5 个真核基因组上与 HiTE、HELIANO、HelitronScanner、RepeatModeler2 和 EDTA 比较。
- 书中现状：已在书中出现。→ 对应 4.3.4（Helitron 从头预测的假阳性）。

### 较早但书中相关的工具（供对照，不属于 2024–2026）
- RepeatCraft：Wong WY, Simakov O (2019). *Bioinformatics*. doi:10.1093/bioinformatics/bty745
- Inpactor2：Orozco-Arias S, et al. (2023). *Briefings in Bioinformatics*. doi:10.1093/bib/bbac511（第 7.4 节讲 Inpactor 系列）

## 二、泛基因组与长读长 TIP 检测（第 8、11、12 章）

### 13. GraffiTE（2024）
- Groza C, Chen X, Wheeler TJ, Bourque G, Goubert C (2024). A unified framework to analyze transposable element insertion polymorphisms using graph genomes. *Nature Communications*. doi:10.1038/s41467-024-53294-2（PMC11484939，**CC BY-NC-ND 4.0，图不可转载**）
- 要点：
  1. 整合结构变异检测和图基因组，从基因组组装或长读长数据中找出多态性 mobile element 插入，再用短读长或长读长做基因型分型。
  2. 演示数据包括 47 个二倍体人类基因组组装、30 个单倍体果蝇组装，以及 23 个玉米品种的长读长数据（用于注释 *bz* 位点的多态性）；另外还分析了大麻泛基因组。
- 书中现状：8.1.3 提到 GraffiTE，但标了 [待确认]，可以补上这条 DOI。

### 14. panREPET（2026）
- Saidi S, Blaison M, del Pilar Rodríguez-Ordóñez D, Confais J, Quesneville H (2026). A reference-free pipeline for detecting shared transposable elements from pan-genomes to retrace their dynamics in a species. *Genome Biology*. doi:10.1186/s13059-026-03984-5（PMC13059284，CC BY 4.0）
- 要点：
  1. 不依赖参考基因组，找出多个个体共有的 TE 插入，并给出每个拷贝的序列和坐标。
  2. 在 42 个 *Brachypodium distachyon* 基因组上，定出两次主要的 TE 爆发：约 22 kya（末次盛冰期）和约 10 kya（全新世），提示环境胁迫与 TE 活动可能有关。
- 书中现状：附录 B 已收录。→ 可配 Fig. 6（按共享材料数分组的插入年龄分布）。

### 15. sTELLeR（2024），长读长 TE 检测
- Bilgrav Saether K, et al. (2024). Detecting transposable elements in long-read genomes using sTELLeR. *Bioinformatics*. doi:10.1093/bioinformatics/btae686（PMC11601167，CC BY 4.0）
- 要点：面向长读长的 TE 检测工具，支持单倍型感知，输出 VCF；比同类工具快 5–48 倍，CPU 时间不到对方的 2%；检测 Alu 的精确度和灵敏度更高。Fig. 2 把它和 TLDR 做了比较。
- 书中现状：已在书中出现。

### 16. 水稻 pan-TE 图谱（2024）
- Li X, Dai X, He H, et al. (2024). A pan-TE map highlights transposable elements underlying domestication and agronomic traits in Asian rice. *National Science Review*. doi:10.1093/nsr/nwae188（PMC11221428，CC BY 4.0）
- 要点：
  1. 新组装 232 个染色体级别基因组，加上 15 个已有组装（流程概述里写的是与 18 个已有基因组整合，两处数字不同，引用时以正文方法为准），构建亚洲栽培稻和野生稻的 pan-TE 图谱。
  2. 检出 177,084 个高质量 TE 变异，并用外群推断衍生状态。
  3. 找到 1,246 个表达变异与 TE 相关、但与 SNP 无关的基因，例如 *OsRbohB*，并用双荧光素酶报告实验验证。

### 17. 水稻 TIP 与耐冷（2025）
- Qian Y, Zhou Z, Ouyang T, et al. (2025). Pangenome analysis of transposable element insertion polymorphisms reveals features underlying cold tolerance in rice. *Nature Communications*. doi:10.1038/s41467-025-62887-4（PMC12357961，CC BY 4.0）
- 要点：
  1. 用泛基因组图和 165 份水稻材料的重测序数据，鉴定出 30,316 个 TIP 位点。
  2. 多态性 TE（pTE）上 H3K27me3 富集程度更高；转录组数据中有 26,914 个 TE 对冷胁迫有响应。
  3. TIP-GWAS 找到两个耐冷基因 *OsCACT* 和 *OsPTR*，并用敲除和过表达材料验证。

### 18. 油菜 pan-TE（2026）
- Yang Z, Fan H, Chen Y, et al. (2026). A Pan-TE Map Reveals the Important Role of Transposable Elements in Gene Expression and Phenotypic Diversity in 2,311 Rapeseed Accessions. *Advanced Science*. doi:10.1002/advs.202512036（PMC12822431，CC BY 4.0）
- 要点：从 14 个油菜基因组中鉴定 8,268,255 个 TE，在 2,311 份材料中获得 TIP；TE-GWAS 找到与 15 个性状相关的 1,427 个 TE（分布在 80 个位点）；*BnaA09.CYP78A9* 附近的 CACTA 类插入中有 8 个串联重复充当增强子。

### 19. 其他
- Miao J, Li D (2026). TEvarSim（PLoS Comput Biol, doi:10.1371/journal.pcbi.1013933），书中已有。
- Sierra P, Durbin R (2024). Identification of transposable element families from pangenome polymorphisms. *Mobile DNA*. doi:10.1186/s13100-024-00323-y，书中已有。

## 三、TE 沉默、表观遗传与演化（第 4、5、6 章）

### 20. SPT6L 与 Pol V 转录（2024）
- Liu Y, Shu J, Zhang Z, et al. (2024). A conserved Pol II elongator SPT6L mediates Pol V transcription to regulate RNA-directed DNA methylation in Arabidopsis. *Nature Communications*. doi:10.1038/s41467-024-48940-8（PMC11127964，CC BY 4.0）
- 要点：SPT6L 以不依赖 Pol II 的方式结合数千个基因间区，并与 Pol V 最大亚基 NRPE1 共定位；*spt6l* 突变体 DNA 甲基化下降，但 Pol V 的富集不变；SPT6L 是维持 Pol V 转录本数量和长度所必需的。→ 对应 5.1.2 经典 RdDM。

### 21. 从头甲基化的「第一轮」（2026）
- Gandhivel VH, et al. (2026). A distinct RNA-directed DNA methylation mechanism drives the pioneering round of DNA methylation in plants. *Science Advances*. doi:10.1126/sciadv.ael4103（PMC13885332，**CC BY-NC 4.0**）
- 要点：已知的 RdDM 通路都依赖已有的 DNA 或组蛋白甲基化来引导下一轮甲基化。作者发现从头甲基化的第一轮机制不同：最上游的因子是 AGO4，它可以靶向新生的 Pol II 转录本；顺序是 siRNA 产生 → AGO4 招募 → Pol II 表达 → Pol V 转录。→ 对应 5.1.3 非经典 RdDM 与新侵入 TE 的初始沉默。

### 22. 小麦活性 Helitron（2026）
- Peng H, Tang L, Hrunyk K, et al. (2026). An active Helitron transposon family in wheat. *Nature Plants*. doi:10.1038/s41477-026-02319-3（PMC13286980，CC BY 4.0）
- 要点：DNA 甲基化降低加上热胁迫，会促使小麦 Xuan–Feng Helitron 家族移动；激活的标志是转录、形成染色体外环状 DNA（eccDNA）和新的体细胞插入；遗传分离和异源重建证明 Feng8 是驱动该家族移动的自主元件。
- 书中现状：已在书中出现。→ 对应 4.3 和 5.3。

## 四、驯化、胁迫与顺式调控（第 4、9 章）

### 23. 枣 pan-TE（2026）
- Li X, Zhang A, Bano M, et al. (2026). The jujube pan-TE map identifies transposable element insertions associated with domestication and pericarp development. *Horticulture Research*. doi:10.1093/hr/uhaf343（PMC12977166，CC BY 4.0）
- 要点：7 个枣基因组中 TE 占 29.05%–30.38%，以 Copia 和 Gypsy 为主；TE 含量与基因组大小正相关（R² = 0.76）；在 1,041 份材料中找到 4,176 个区分野生和栽培群体的 TIP。摘要写的是 *ZjCESA4* 上游的 Gypsy 插入，与果皮变薄有关。

### 24. 胡萝卜 MITE 与 LHY/RVE（2026）
- Macko-Podgórni A, et al. (2026). Cis-regulatory effects of carrot miniature inverted-repeat transposable elements on the expression of genes controlled by LHY/RVE transcription factors. *Horticulture Research*. doi:10.1093/hr/uhaf360（PMC13102513，CC BY 4.0）
- 要点：胡萝卜 MITE 富含 LHY/RVE 转录因子结合位点，DAP-seq 验证了这一点；DcTourist_15 家族的插入多态性与邻近基因在正常条件和热胁迫下的表达变化相关。→ 对应 4.2.3。

### 25. 谷子 TE 多态性与表观变异（2026）
- Guo W, Tang S, Sui Y, et al. (2026). Transposable element polymorphisms underlie epigenetic variation and phenotypic diversification during foxtail millet domestication. *Nature Communications*. doi:10.1038/s41467-026-79325-8（PMC13882066，**CC BY-NC-ND 4.0**）
- 要点：分析 60 份野生和栽培谷子的甲基化组，找到 76,815 个与多态性 TE 插入相关的差异甲基化区域；*SiGW3* 5' UTR 中的两个 PIF-Harbinger 插入影响株型、穗型和粒大小。

### 26. 小麦亚基因组分化（2025）
- Jia J, Deng P, Li ... (2025). Transposable elements drive the subgenomic divergence of homoeologous genes to shape wheat domestication and improvement. *Plant Communications*. doi:10.1016/j.xplc.2025.101341（PMC12177504，**CC BY-NC-ND 4.0**）
- 要点：超过 40% 的 TE 家族在小麦三个亚基因组间分布有偏；约 95.0%（113,421）的基因与 TE 共定位。

## 五、葡萄（第 10 章）

### 27. 山葡萄 TE 变异与气候适应（2026）
- Ma Z, Xu X, Peng W, et al. (2026). Population genomics reveals association of transposable elements variants with climatic adaptation in wild Amur grape. *Nature Communications*. doi:10.1038/s41467-026-70026-w（PMC13056911，**CC BY-NC-ND 4.0**）
- 要点：构建图泛基因组 Vampan_V1.0，用 31 个自然群体 330 份样本的重测序数据得到 48,308,434 个短变异和 127,094 个 TE 相关结构变异（TEV）；SNP 在 TEV 周围偏多；在未来气候情景下，推测的适应性 TEV 使遗传偏移降低 7.3%–8.2%。→ 对应 10.3.2。

### 28. 栽培葡萄泛基因组（2026）
- Pierre B, Bacilieri R, This D, et al. (2026). Pangenomic analyses in the cultivated grapevine confirm high genomic collinearity and extensive dispensable gene content likely involved in adaptation. *G3*. doi:10.1093/g3journal/jkag168（PMC13535373，CC BY 4.0）
- 要点：新组装 9 个栽培品种基因组，比较了 15 个品种的基因和 TE 含量，共线性高度保守；每个单倍型用 panEDTA 独立注释，得到 5,527 个 panTE 家族；55,662 个直系同源基因中 55.3% 为 dispensable；用泛基因组图做 GWAS，找到 32 个以 PN40024 为参考时检不出的位点。→ 对应 10.1.3，可配 Fig. 3。

### 29. 黑比诺克隆的基因组与甲基化组图谱（2026）
- Callipo P, Robinson ..., Schmidt ..., Voss-Fels ... (2026). A dual genome-methylome map of clonal evolution in grapevine. *Genome Biology*. doi:10.1186/s13059-026-04184-x（PMC13352677，CC BY 4.0）
- 要点：构建黑比诺分相二倍体参考基因组，约 12% 的基因组处于较长的纯合片段中；对 23 个克隆做 Nanopore 测序，得到 67,277 个 SNP 和 4,037 个 SV，克隆间 SV 多与重复 DNA（重复区域和着丝粒重复）有关；甲基化多态性为 CG 15,986、CHG 52,158、CHH 32,062 个；仅用 CG 和 CHG 甲基化重建出的克隆关系与 SNP 谱系一致。→ 对应 9.3 和 10.3.1，可配 Fig. 1。

### 30. 葡萄分相表观基因组与甲基化遗传（2025）
- Cochetel N, Vondras AM, Figueroa-Balderas R, et al. (2025). Phased epigenomics and methylation inheritance in a historical Vitis vinifera hybrid. *Genome Biology*. doi:10.1186/s13059-025-03858-2（PMC12621364，CC BY 4.0）
- 要点：组装赤霞珠及其亲本（品丽珠、长相思）的分相基因组；甲基化标记的克隆保守性低于遗传多态性，但仍表现出明显的遗传性；用单一线性参考分析甲基化会带来偏差，序列图能更准确地定量等位基因特异的甲基化。

### 31. 葡萄果实甲基化组（2025）
- Kong J, Ma Y, Huang ..., et al. (2025). The grape berry methylome reveals tissue-specific features associated with metabolism in ripening. *Horticulture Research*. doi:10.1093/hr/uhaf238（PMC12682070，CC BY 4.0）
- 要点：成熟过程中全基因组甲基化逐步升高，TE、基因体及其邻近区域的 CHH 甲基化尤其明显；甲基化抑制剂（zebularine 和 RG108）在离体条件下延缓果实成熟。

### 32. 其他葡萄文献（只核对了题录）
- Liu Z, et al. (2024). Grapevine pangenome facilitates trait genetics and genomic breeding. *Nature Genetics*. doi:10.1038/s41588-024-01967-5（**CC BY-NC-ND 4.0**）。由 18 个新的分相 T2T 组装和 11 个已发表组装构建 Grapepan v.1.0；466 份材料中有 236,449 个 SV。
- Guo L, et al. (2025). Super pangenome of Vitis. *Nature Genetics*. doi:10.1038/s41588-025-02111-7，第 10 章已引用。
- Liu Y, et al. (2025). 连续开花结果性状（Hortic Res, doi:10.1093/hr/uhaf228，CC BY 4.0）：在「Julian」中找到 558 个特有 SV。

## 六、按章节的延伸阅读索引
- 第 4 章：DeepHel（Helitron 注释）；小麦 Xuan–Feng Helitron 与 eccDNA；胡萝卜 MITE 的顺式调控。
- 第 5 章：SPT6L–Pol V；AGO4 主导的第一轮从头甲基化；葡萄果实成熟期 CHH 高甲基化。
- 第 6 章：panREPET 在短柄草中的两次 TE 爆发（22 kya、10 kya）；可配 panREPET Fig. 6。
- 第 7 章：HiTE、MCHelper、TE_Bench、panHiTE、Repbase 并入 Dfam（CC0）；Earl Grey 一致性序列长度数据。
- 第 8 章：GraffiTE DOI；水稻、油菜 pan-TE/TIP 图谱；TIP-GWAS。
- 第 9 章：枣、谷子、小麦、油菜中与驯化或性状相关的 TIP。
- 第 10 章：山葡萄 TEV 与气候适应；栽培葡萄 panTE；黑比诺克隆 SV 与甲基化；赤霞珠亲子甲基化遗传。
- 第 11 章：TEtrimmer 报告图（Fig. 4）可作为文库精修的示例输出。
- 第 12 章：TE_Bench 与基准规范；DeepHel 等深度学习工具；Dfam/Repbase 开放化。

## 七、核对统计
- 上文列出并经 Crossref 复核题名、年份、期刊和第一作者的 DOI 共 32 个（含 RepeatCraft 2019、Inpactor2 2023 两个较早工具，以及 EDTA v2、ParTEA 两个预印本）。
- 其中 CC BY 4.0 的论文：HiTE、Earl Grey、MCHelper、TEtrimmer、Dfam/Repbase、DeepHel、panREPET、sTELLeR、水稻 pan-TE、水稻耐冷 TIP、油菜 pan-TE、SPT6L、小麦 Helitron、枣、胡萝卜 MITE、栽培葡萄泛基因组、黑比诺克隆、赤霞珠表观基因组、葡萄果实甲基化组等。
- 非 CC BY 4.0（只能引用文字，不能转载图）：panEDTA（BY-NC）、GraffiTE、panHiTE、EDTA-GUI、TE_Bench、ColabCuraTE、Sci Adv 2026 RdDM（BY-NC）、山葡萄、谷子、小麦亚基因组、Liu 2024 葡萄泛基因组（均为 BY-NC-ND）。
