# 第11章 实践工作流：以葡萄基因组为例的端到端分析

![TE library workflow](../../figures/guide/te_workflow_v2.png)

*图：把操作流程画成一张图：从逐个单倍型运行 EDTA 到下游分析共七步，并标出哪种产物可以用作 `--curatedlib` 或基因 soft-mask（只有通过门控的可信文库可以）。示意图，据 README 操作流程为本仓库绘制；可编辑 SVG：[`te_workflow_v2.svg`](../../figures/guide/te_workflow_v2.svg)。*

## 11.1 数据准备、软件环境与单基因组转座子从头注释实战

### 11.1.1 公开葡萄参考基因组的获取、完整性检查与头文件标准化清理

开展转座子注释之前，先要检查输入基因组序列。以栽培葡萄（*Vitis vinifera*）参考系PN40024为例，可以从NCBI GenBank/RefSeq、Ensembl Plants或葡萄专用基因组数据库（如Grapedia）下载最新参考基因组FASTA文件，例如基于PacBio HiFi构建的端粒到端粒T2T无间隙组装版本（doi:10.1093/hr/uhad061），或广泛使用的12X.v2版本，同时获取配套的蛋白质编码基因注释文件（GFF3格式）和编码序列文件（CDS FASTA格式）。下载后不要直接提交注释软件运行。通常需先完成三项基础质控与预处理。

第一项是序列基本统计与完整性检查。可用`seqkit`[待确认]或`samtools faidx`[待确认]核查基因组的染色体条数、总碱基数、N50长度以及未知碱基`N`的占比：

```bash
# 查看基因组序列基础统计信息
seqkit stats -a PN40024_T2T.fa

# 统计每条染色体的长度及N碱基数量
seqkit fx2tab -n -l -B N PN40024_T2T.fa | head -n 25
```

高质量的栽培葡萄单倍体参考基因组总长度一般稳定在480 Mb至500 Mb之间，包含19条主染色体（`chr01`至`chr19`），T2T组装的主染色体内部几乎不含测序间隙`N`（doi:10.1093/hr/uhad061）。检查时要留意杂序列。如果FASTA文件中混有叶绿体基因组（chloroplast）、线粒体基因组（mitochondrion）或大量短于10 kb的碎片化未挂载支架（unplaced scaffolds），应先剔除细胞器序列。细胞器基因组不含典型的真核核内转座子，而且其高GC/AT偏倚以及插入核基因组的NUMTs、NUPTs片段，都会干扰从头重复序列聚类。

第二项是FASTA头文件（header）的标准化清理。不少注释报错都源于此。从公共数据库直接下载的FASTA文件，序列名称往往很长且带有空格、竖线`|`、冒号`:`、括号或逗号，例如`>NC_012007.3 Vitis vinifera cultivar PN40024 chromosome 1, whole genome shotgun sequence`。RepeatMasker、LTRharvest、BLAST和底层Perl解析脚本对序列ID的长度与字符格式限制严格，遇到空格会截断ID导致上下游坐标错位，长度超过15至20个字符时也可能直接触发格式化溢出报错。运行任何注释工具之前，需将基因组FASTA以及配套GFF3、CDS文件中的染色体名称统一精简为仅含字母、数字和下划线、长度不超过15个字符的短标识符（如`chr01`至`chr19`）：

```bash
# 仅保留FASTA头文件第一个空格前的标识符，并检查是否有非法字符
awk '/^>/{print $1; next} {print}' PN40024_T2T.fa > PN40024.tmp.fa

# 若原始ID为NCBI登录号，可借助映射表（old_id \t new_id）批量替换为 chr01..chr19
seqkit replace -p '^(\S+)' -r '{kv}' -k chr_name_map.tsv PN40024.tmp.fa > PN40024.clean.fa

# 验证清理后的头文件格式并建立索引
grep '^>' PN40024.clean.fa
samtools faidx PN40024.clean.fa
```

第三项是检查软屏蔽小写碱基与换行符。部分公共数据库提供的参考基因组已经过初步软屏蔽，含有大量小写字母`a/t/c/g`，有时还混有Windows换行符（`\r\n`）。为避免既有软屏蔽干扰从头注释，应先将全基因组序列统一转为大写字母并规范行宽（例如每行60或80 bp），同时准备好对应版本的纯编码序列文件`PN40024.cds.fa`（每个基因只保留最长代表性转录本CDS），供后续整合注释剔除误判的宿主编码基因。

### 11.1.2 软件环境部署（Conda与容器）及计算资源配置

整合型转座子注释流程EDTA（doi:10.1186/s13059-019-1905-y）串联了LTRharvest（doi:10.1186/1471-2105-9-18）、LTR_FINDER（doi:10.1093/nar/gkm286）、LTR_retriever（doi:10.1104/pp.17.01310）、TIR-Learner、HelitronScanner、RepeatModeler（doi:10.1073/pnas.1921046117）、RepeatMasker以及Perl、Python、TensorFlow、BLAST+等数十个底层软件与运行库。手动逐一源码编译很难维护。在Linux服务器或高性能计算（HPC）集群上，这么做很容易遇到Perl模块版本冲突、Python深度学习库依赖报错或RepeatMasker数据库路径错乱。

目前稳妥且可重复的部署方案有两种，即容器化部署（Singularity/Apptainer或Docker）和Mamba/Conda独立环境部署。共享集群优先采用容器方案。在高校和科研院所的计算集群上，普通用户通常没有Docker的root权限，但普遍可使用Singularity或Apptainer。直接拉取官方预构建的EDTA容器镜像，能将全部底层依赖固定在已验证的环境中，跨集群迁移时不易发生依赖冲突：

```bash
# 拉取官方EDTA容器镜像（具体版本号可按需替换）
apptainer pull edta.sif docker://quay.io/biocontainers/edta:2.2.2--hdfd78af_0  # [待确认]

# 测试容器内EDTA及核心子工具是否正常调用
apptainer exec edta.sif EDTA.pl -h
apptainer exec edta.sif RepeatMasker -v
```

本地工作站则更适合独立环境。如果在Linux工作站上调试或二次开发，可用`mamba`（Conda的C++高速替代品）创建完全隔离的环境，不要将其装入`base`环境：

```bash
# 创建名为edta的独立环境并安装EDTA及常用辅助工具
mamba create -n edta -c conda-forge -c bioconda edta bedtools seqkit samtools mafft
mamba activate edta
```

提交作业前需合理估算计算资源。针对约500 Mb的栽培葡萄基因组，合理的配置既能避免内存溢出（OOM）导致作业被集群队列强杀，也能防止过度申请核数拉长排队时间。运行包含TIR-Learner和RepeatModeler的完整EDTA流程时，常规峰值内存通常在32 GB至64 GB之间，集群脚本建议申请64 GB至128 GB以留出安全余量。

CPU线程数并非越多越快。在`--threads`参数设置上，EDTA内部部分Perl串联步骤和单基因组LTRharvest属于单线程或轻度并行，而RepeatMasker（RMBlast）与RepeatModeler超过32至40个线程后容易遭遇磁盘I/O瓶颈。葡萄单基因组注释配置16至32个CPU核心性价比最高，开启`--sensitive 1`跑完全流程通常耗时6至18小时，具体取决于磁盘读写速度与CPU主频。此外，全基因组自比对和RepeatMasker搜索会产生大量中间临时文件，工作目录所在分区至少应有50 GB至100 GB以上的可用空间，避免运行后期因磁盘写满而中断。

### 11.1.3 在葡萄基因组上运行从头转座子注释的完整命令与参数解析

数据和环境就绪后即可运行注释。先建立独立目录，再调用EDTA（doi:10.1186/s13059-019-1905-y）执行葡萄基因组的端到端从头转座子注释。下面给出容器调用示例，Conda环境省去`apptainer exec edta.sif`前缀即可：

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

运行命令前应先明确各参数的实际作用。`--genome ../PN40024.clean.fa`指定已完成头文件标准化清理的葡萄参考基因组FASTA文件。`--species others`用于指定辅助识别TIR DNA转座子候选体的物种类型，官方可选值为`Rice`、`Maize`或默认的`others`；葡萄属于非水稻、玉米的双子叶木本植物，设为`others`即可按通用植物模式识别与过滤（doi:10.1186/s13059-019-1905-y）。`--step all`指示执行从原始结构预测、交叉过滤、一致性文库构建到最终注释的全部阶段。如果流程中途因集群超时中断，保持`--overwrite 0`重新提交，EDTA会自动检测已完成的中间目录并断点续跑；若只重跑某一模块，则把`--step`改为`filter`、`final`或`anno`。

`--cds ../PN40024.cds.fa`负责清除宿主基因污染，作用很关键。提供葡萄的高质量蛋白质编码序列（CDS）后，EDTA在构建一致性文库时会用BLAST识别并剪除DNA转座子（DNA TE）与未分类重复序列中与宿主CDS高度同源的区段，从而大幅降低将NLR抗病基因等宿主多拷贝基因误判为转座子的风险，而LTR、LINE与SINE反转录转座子条目则会整条保留。输入的CDS文件本身必须先做质控。如果其中混入大量未经屏蔽而误预测出来的转座子假基因，反而会把真实的DNA转座子或未分类转座子区段从文库中误删。

敏感度与输出由后三个参数控制。正如第7.2.1节所述，默认结构预测模块只覆盖LTR、TIR和Helitron，开启`--sensitive 1`后，EDTA（doi:10.1186/s13059-019-1905-y）会在结构屏蔽的剩余基因组上调用RepeatModeler（现今更新的流程常配套2020年发表的RepeatModeler2，doi:10.1073/pnas.1921046117），专门检出非LTR反转录转座子（LINE、SINE）及高度退化的古老高拷贝重复家族，构建完整葡萄转座子图谱时建议设为`1`。`--anno 1`会在建成非冗余一致性文库后自动调用RepeatMasker，完成全基因组同源注释、坐标整合与汇总统计。`--evaluate 0`用于关闭额外的分类一致性评估模块；该步骤在大型基因组上耗时很长且对常规注释非必需，通常先设为`0`，拿到核心结果后再用第11.2节的多维质控脚本独立评估。

### 11.1.4 核心输出文件解读与常见报错、异常统计值核查

当`edta.run.log`末尾出现完成提示且无致命错误退出时，运行目录中会生成一系列结果文件。常用核心文件共有五个。后续分析和下游基因注释需重点掌握它们的结构与用途：

1. `PN40024.clean.fa.mod.EDTA.TElib.fa`是非冗余转座子一致性文库。该文件以FASTA格式保存所有过滤、去冗余后的葡萄特异性转座子一致性序列，每条序列的头文件采用`序列名#分类标签`（如`TE_00001234#LTR/Gypsy`、`TE_00005678#DNA/DTC`、`TE_00009012#MITE/DTH`）的RepeatMasker兼容格式，可直接用于手工精修、泛基因组文库合并或对其他葡萄品种做统一屏蔽。它是全流程最核心的产物。
2. `PN40024.clean.fa.mod.EDTA.TEanno.gff3`为全基因组转座子综合注释文件，整合了完整结构拷贝与RepeatMasker同源碎片拷贝的GFF3坐标。第3列（Feature）标明分类。第9列（Attributes）包含`ID`、`Name`、`Classification`、`Sequence_ontology`、`Identity`（与一致性序列的相似度）及`Method`（区分该拷贝由`structural`结构预测还是`homology`同源比对检出）。
3. `PN40024.clean.fa.mod.EDTA.intact.gff3`仅收录基因组中结构完整的转座子拷贝，包括具有完整LTR边界、TSD及完整TIR结构的元件。完整LTR条目在第9列直接记录`ltr_identity`（5'-LTR与3'-LTR的碱基一致性）。第11.2.2节直接用它估算年代。
4. `PN40024.clean.fa.mod.EDTA.TEanno.sum`为全基因组转座子分类汇总表。该表按Ⅰ类（LTR下的Copia、Gypsy、unknown）和Ⅱ类（TIR下的DTA、DTC、DTH、DTM、DTT及Helitron）等层级，汇总各自的拷贝数（Count）、覆盖碱基总数（bpMasked）以及占全基因组的百分比（%masked）。拿到结果后应先核查此表。
5. `PN40024.clean.fa.mod.MAKER.masked`是默认输出的屏蔽基因组，但多为硬屏蔽。现代基因预测流程大多需要软屏蔽版本。如果下游使用BRAKER3等基因预测工具，建议用精修后的`TElib.fa`单独运行一次`RepeatMasker -xsmall`，自行生成软屏蔽基因组。

拿到`TEanno.sum`后不要直接把数字抄进论文，应先核查常见报错和异常统计值。首先看总占比是否合理。栽培葡萄（~500 Mb）的转座子总占比通常在40%至55%之间[待确认]，若总占比异常偏低（例如低于20%），很可能是LTR分支或RepeatMasker中途报错退出、仅输出了局部结果，需立刻检查`edta.run.log`及子目录`*.EDTA.raw/LTR/`中是否生成了非空的`*.LTRlib.fa`。

其次核查异常偏高的类群。如第4.3.4节所述，HelitronScanner在复杂植物基因组上假阳性偏高，而葡萄基因组中高置信度Helitron占比通常处于较低水平（多在数个百分点以内）[待确认]。若`TEanno.sum`中Helitron占比升至15%甚至20%以上，说明过滤失灵或混入了大量虚假片段，必须排查多拷贝与CDS污染。另外，如果`Unknown`（未分类）占比超过转座子总量的20%，表明`--sensitive 1`调用RepeatModeler找出的大量重复序列尚未完成蛋白域分类，需在下一节通过TEsorter和精修流程做二次归类与清理。

## 11.2 转座子文库精修、插入时间估算与基因组分布可视化

### 11.2.1 葡萄注释结果的质量检查与高丰度家族精修实战

自动注释结果不能直接用于演化分析。进入下游前，需先完成三步标准质量检查（QC）：计算LAI指数、排查与编码基因外显子的异常重叠，以及对高丰度未分类家族做分类升级与精修。

第一步计算LTR组装指数（LAI）。借助EDTA子目录`PN40024.clean.fa.mod.EDTA.raw/LTR/`中由LTR_retriever生成的完整LTR列表（`*.pass.list`），配合全基因组RepeatMasker输出文件（`*.out`），直接调用`LAI`程序（doi:10.1093/nar/gky730）计算全基因组及每条染色体的LAI得分：

```bash
# 运行LAI评估葡萄基因组重复区组装与LTR注释完整性
LAI \
  -genome PN40024.clean.fa \
  -intact PN40024.clean.fa.mod.EDTA.raw/LTR/PN40024.clean.fa.mod.pass.list \
  -all PN40024.clean.fa.mod.EDTA.anno/PN40024.clean.fa.mod.out \
  -t 16
```

结果写入`*.out.LAI`。对于高质量HiFi或T2T组装的PN40024葡萄基因组，全基因组校正LAI值通常应达到参考级以上乃至黄金级（$\text{LAI} \ge 20$，doi:10.1093/nar/gky730；doi:10.1093/hr/uhad061）。若某条染色体局部滑动窗口的LAI值骤降，可结合基因组坐标核查该区域是否存在未闭合的组装缺口或古老着丝粒卫星阵列。

第二步排查转座子与宿主外显子的重叠。利用`bedtools`[待确认]将转座子注释GFF3与葡萄高质量基因注释中的CDS外显子坐标取交集，统计每个转座子家族覆盖宿主CDS的总碱基数，找出被误判的宿主多拷贝基因（如NLR抗病基因）：

```bash
# 从基因注释GFF3中提取CDS区间并合并重叠区域
awk '$3=="CDS"' PN40024.gene.gff3 | bedtools sort -i - | bedtools merge -i - > PN40024.cds.bed

# 计算每个转座子注释条目与宿主CDS的重叠长度
bedtools intersect -a PN40024.clean.fa.mod.EDTA.TEanno.gff3 -b PN40024.cds.bed -wo > te_cds_overlap.tsv

# 按转座子家族汇总与CDS重叠的总碱基数，排查排名前20的高风险污染家族
awk -F'\t' '{match($9, /Name=([^;]+)/, arr); cov[arr[1]] += $NF} END {for (k in cov) print k "\t" cov[k]}' te_cds_overlap.tsv | sort -k2,2nr | head -n 20
```

接着核查排名前20的高风险家族。从`TElib.fa`中提取对应序列，用`DIAMOND`[待确认]或`BLASTX`比对至剔除了转座子蛋白的UniProt/Swiss-Prot植物蛋白数据库。如果某家族高置信度匹配到NB-ARC、LRR抗病结构域、蛋白激酶或转录因子，且两端缺乏真实转座子特征边界，即可判定为宿主基因污染，将其ID写入黑名单并从`TElib.fa`中剔除。

第三步处理高丰度的未分类家族。对`TElib.fa`中标记为`Unknown`或`LTR/unknown`的序列，按其在全基因组`TEanno.gff3`中的累计覆盖碱基数从高到低排序，优先对前50至100个高丰度家族运行TEsorter[待确认]（基于REXdb植物转座子蛋白域库）做结构域扫描：

```bash
# 提取所有Unknown家族序列并用TEsorter进行植物转座子蛋白域精细分类
seqkit grep -r -p '#Unknown|LTR/unknown' PN40024.clean.fa.mod.EDTA.TElib.fa > unknown_te.fa
TEsorter unknown_te.fa -db rexdb-plant -p 16  # [待确认]
```

对于TEsorter仍无法分类的高丰度未知家族，可借助半自动工具（如TEtrimmer）[待确认]或按标准流程手动精修。手动精修时，用`BLASTN`在葡萄基因组中提取该家族相似度 $\ge 80\%$ 的前20个代表性拷贝，向两侧各延伸1000 bp，用`mafft --auto`做多序列比对后导入可视化软件，检查两端从保守区过渡到随机侧翼的边界与TSD特征，同时绘制自比对点阵图剔除呈规则网格状的串联卫星重复。精修完成后还需重跑一次屏蔽。用升级版文库执行`RepeatMasker -pa 32 -gff -xsmall -lib PN40024.TElib.curated.fa PN40024.clean.fa`，即可获得用于后续分析和基因预测的软屏蔽注释。

### 11.2.2 完整LTR插入时间估算（K2P距离）与爆发年代分布可视化

估算葡萄基因组中*Ty3/Gypsy*与*Ty1/Copia*两大超家族的历史爆发波次，依据第6.1.1节推导的LTR分子钟公式 $T = K / (2r)$。分析直接依托LTR_retriever产出的完整LTR结果，编写透明、可复现的计算脚本即可完成。计算前需先核对参数。

具体做法是从`*.pass.list`（或`intact.gff3`）中提取每条完整LTR的5'-LTR与3'-LTR精确坐标，用`bedtools getfasta`提取两段序列，再逐对运行`mafft`双序列比对，计算转换比例 $P$ 与颠换比例 $Q$，代入Kimura双参数（K2P）公式求得演化分歧度 $K$。LTR_retriever（doi:10.1104/pp.17.01310）在`*.pass.list`中已经给出了每条完整LTR的碱基一致性（Identity）以及按默认替代率估算的初步插入时间。这一默认结果不宜直接照搬。建议自行提取 $K$ 值，并显式设定适合葡萄的中性替代率 $r$ 重新换算。

原因在于草本与木本植物的替代率差异。LTR_retriever的默认替代率参数面向水稻、玉米等一年生禾本科草本植物（$r = 1.3 \times 10^{-8}$ 次替换/位点/年），而葡萄是世代周期漫长的多年生木本植物，年均中性核苷酸替代率明显低于禾本科草本。文献中针对葡萄或木本被子植物常用的替代率区间多在 $2.5 \times 10^{-9}$ 至 $7.0 \times 10^{-9}$ 次替换/位点/年之间[待确认]。发表论文时，应在方法学部分明确写出所用 $r$ 值及文献出处，或同时提供以分歧度 $K$ 为横坐标的原始分布图，方便不同研究间横向比较。

下面用R脚本完成换算与绘图。脚本读取整理好的完整LTR分歧度表（包含`Superfamily`与`K2P_distance`两列），换算插入年代（单位：百万年前，Ma），并绘制*Gypsy*与*Copia*的爆发年代核密度分布图：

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

读图时需注意两端形态的生物学含义。如果某超家族在 $T \approx 0$ 至 $1\text{ Ma}$ 处呈现尖锐高峰，说明该超家族在晚近地质时期（甚至延续至冰期后）依然保持活跃扩增。曲线在 $5\text{ Ma}$ 之后迅速拖尾归零，并不代表葡萄在500万年前缺乏转座子，这主要源于不等同源重组（形成solo-LTR）与非法重组对古老完整拷贝的持续清除。

### 11.2.3 滑动窗口统计（转座子密度、基因密度与GC含量）与染色体可视化

葡萄染色体具有明显的区室化格局。正如第6.2.1节和第10.1.2节所述，着丝粒与近着丝粒区高度富集*Gypsy*，常染色质臂富集基因与MITEs/DNA转座子。为在全基因组尺度直观验证这一分布，可将基因组切分为等宽的滑动窗口（sliding windows），同步统计各窗口内的GC含量、基因密度以及主要转座子超家族的碱基覆盖占比。葡萄单条染色体长约15至35 Mb，窗口宽度常设为200 kb或500 kb；绘制圈图时多令步长等于窗口大小（非重叠窗口），绘制平滑热图时可取窗口大小的一半。

窗口特征表可分三步算出。借助`bedtools`[待确认]依次切分窗口、统计GC含量并计算各类区间的覆盖占比：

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

计算覆盖占比前务必先合并重叠区间。运行`bedtools coverage`之前，应先对各类转座子的BED区间执行`bedtools merge`，防止嵌套或轻微重叠的注释条目导致同一碱基被重复统计。尽管`bedtools coverage`的第7列本身按碱基并集计算覆盖比例，提前执行`merge`仍能显著加快运算速度，也能避免下游自编脚本求和时超过100%。

生成上述四个标准化表格后，可在R语言中用`circlize`[待确认]绘制基因组圈图（Circos plot），轨道由外向内依次排布：最外圈为葡萄19条染色体骨架刻度，第二圈为基因密度热图，第三圈为*Gypsy*密度折线/面积图，第四圈为*Copia*密度图，第五圈为DNA转座子/MITEs密度图，最内圈为GC含量曲线。圈图能直接呈现染色体的区室差异。每条染色体中央的近着丝粒区域表现为基因密度极低而*Gypsy*密度高企的互补格局，染色体两臂则呈现出基因与短小DNA转座子同步升高的常染色质特征。

### 11.2.4 特定基因座（以*VvmybA*位点为例）的局部转座子提取与结构可视化

宏观统计后，常需细查具体基因座。本节以第10.2节剖析过的栽培葡萄2号染色体果皮色泽位点*VvmybA1*基因座（doi:10.1126/science.1095011）为例，在单碱基精度上提取目标基因上下游的转座子注释，并与不同果色品种的单倍型开展局部结构比对与可视化。

第一步是提取目标基因座的局部窗口。先锁定*VvmybA1*坐标，再向其上下游各延伸50 kb，提取该区间内的基因注释、转座子注释与参考序列：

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

第二步做跨单倍型局部序列比对。在葡萄中，PN40024源自黑皮诺自交后代，其*VvmybA1*启动子区携带完整的*Gret1*插入，表现为白皮等位基因结构。如果同时获取红皮葡萄功能单倍型（不含*Gret1*插入）或粉红芽变单倍型（含*Gret1* solo-LTR）对应区间的局部FASTA序列`RedGrape_vvmyba.fa`，可用`minimap2`[待确认]做局部全序列比对：

```bash
# 使用minimap2进行两个单倍型局部基因座的精确比对，输出PAF格式
minimap2 -cx asm5 --eqx PN40024_vvmyba.fa RedGrape_vvmyba.fa > vvmyba_hap_align.paf
```

将`vvmyba_genes.gff3`、`vvmyba_tes.gff3`以及局部比对结果`vvmyba_hap_align.paf`导入R包`gggenomes`[待确认]（或Python的`pyGenomeViz`），即可绘制局部微共线性结构图。成图包含上下两条并行染色体轨道。*VvmybA1*的外显子与内含子在两条轨道上清晰对齐，白皮单倍型启动子区上方则插入一段长约10 kb的*Gret1*（`LTR/Gypsy`）元件，共线性连线在*Gret1*两侧中断并紧贴5 bp TSD闭合。

## 11.3 葡萄群体重测序TIPs鉴定与候选功能位点筛选实战

### 11.3.1 葡萄群体短读长数据质控、参考基因组比对与TIPs检测流程

第11.1与11.2节已在栽培葡萄PN40024参考基因组上建成去污染且经头部精修的转座子一致性文库（`PN40024.TElib.curated.fa`）与全基因组转座子注释文件（`PN40024.TEanno.curated.gff3`）。本节将分析推进到群体尺度。下文利用公开的葡萄全基因组短读长重测序数据（如从NCBI SRA或ENA数据库获取的欧亚栽培葡萄与野生葡萄双端Illumina数据），演示从原始FASTQ文件到群体转座子插入多态性（TIPs）鉴定的完整流程。

筛选样本时需控制测序深度。正如第8.1.4节所述，栽培葡萄是高度杂合的二倍体作物，为了在杂合位点（`0/1`）上稳定捕获双向不一致配对读长（DRP）与分裂读长（SR），应优先挑选平均测序深度不低于15x至20x、读长为150 bp双端测序（PE150）的样本。

第一步是原始短读长质控与接头切除。用质控工具`fastp`[待确认]对每个葡萄样本的原始双端测序文件执行自动去接头、低质量碱基修剪（Q20过滤）与短读长剔除：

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

第二步是比对、排序与PCR重复标记。用`bwa mem`[待确认]将质控后的双端读长比对到清理后的参考基因组`PN40024.clean.fa`上，有两个操作细节不能遗漏。其一，比对时必须通过`-R`参数添加规范的读长组（Read Group）标签，供下游群体工具识别样本；其二，比对排序后必须用`samtools markdup`[待确认]（或Picard MarkDuplicates）标记并排除PCR扩增重复。如果不去除PCR重复，单条偶然错配的异常读长经PCR扩增出10条相同拷贝，就会被TIPs检测软件误判为可靠的DRP或SR支持簇，从而引入大量假阳性插入：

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

第三步检测非参考插入与参考缺失。在植物重测序群体中，TEMP2[待确认]（或MELT、TEPID）常用于兼顾运行效率与假阳性控制。运行TEMP2之前，需将第11.2节得到的精修注释文件`PN40024.TEanno.curated.gff3`转换为6列标准BED格式（`chr, start, end, family_name, score, strand`），确保第4列的家族名称与`PN40024.TElib.curated.fa`中的序列ID严格一一对应。随后分别调用TEMP2的插入模块与缺失模块，同步检测该葡萄样本的非参考插入（non-reference TIPs）与参考缺失（reference TIPs）。

调用两个模块时需注意参数差异。在`TEMP2 insertion`命令中，转座子一致性文库应通过大写`-R`参数指定，小写`-r`在官方脚本中用于指定双端测序的read2 FASTQ文件。运行`TEMP2 absence`前，还需先将参考基因组FASTA转换为2bit格式文件（例如`PN40024.clean.2bit`），并通过必选参数`-t`传入；此外`TEMP2 absence`不支持`-p`选项，应予删除：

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

样本量达百份或千份时需并行化处理。可将上述质控、比对与单样本TEMP2检测步骤封装为集群数组作业脚本（例如Slurm作业数组），对所有样本并行提交。

### 11.3.2 群体水平合并、多维过滤质控与标准VCF/基因型矩阵构建

单样本检测完成后，每份葡萄样本都会各输出一份非参考插入列表与参考缺失列表。接下来要完成群体层面的整合。这一步需要将上百份独立样本的断点合并为统一的群体多态位点集，执行多维过滤质控，并构建可用于下游群体遗传学与TE-GWAS的标准VCF基因型矩阵。

第一步是跨样本断点聚类与位点合并。由于不同样本的测序文库插入片段长度和局部覆盖度存在细微波动，同一个真实的非参考转座子插入在样本A中报出的坐标可能是`chr02:14201050`，而在样本B中可能报为`chr02:14201058`（仅有SR精度）甚至`chr02:14201180`（仅有DRP精度）。跨样本合并必须同时设定坐标合并窗口与家族一致性约束：具备精确SR断点的位点一般按±20 bp至±50 bp合并，仅靠DRP定位的位点按±200 bp至±500 bp合并，且只有注释为同一转座子家族（或同一超家族）且插入方向一致的候选事件，才合并为同一个群体多态位点。参考缺失位点的合并更直接，因为所有样本共享同一份`PN40024.TEanno.curated.bed`参考注释，只需按参考转座子的唯一ID对齐汇总即可。

第二步执行位点级与样本级过滤质控。原始群体位点列表混有测序噪音与比对假象，需依次施加五项筛选：

1. 过滤低支持读长与单侧模糊断点。单样本检出层面应剔除仅由极少数读长（例如支持读长总数 $< 3$ 或 $< 5$）支撑的低置信度事件。群体层面则优先保留在至少部分阳性样本中同时具备双向（5'端与3'端）DRP支持（如TEMP2中的`1p1`类型）或精确SR软裁剪断点的位点，剔除仅有单侧模糊信号（`2p`）且全群体均无SR支持的孤立假阳性。
2. 二次回溯区分纯合参考与缺失。正如第8.1.4节指出的，绝不能把某样本未报出阳性直接填作纯合空位点`0/0`。对每一个合并后的群体TIP位点，需编写脚本或调用分型模块，回查每个样本BAM文件在该位点上下游的正常跨界参考支持读长数（reference-supporting reads）与变异支持读长数（alternate-supporting reads）。若该位点总有效覆盖深度过低（例如 $< 5\times$）或读长比对质量极差（平均 $\text{MAPQ} < 20$），必须赋值为缺失基因型`./.`；若参考支持读长充足且变异支持读长为0，赋值为纯合参考`0/0`；若两者同时达到阈值，考虑到短读长参考比对偏倚，变异读长占比在0.15至0.80之间即可判为杂合`0/1`；若变异支持读长充足且几乎无跨界参考读长（变异读长占比 $> 0.80$ 或 $> 0.85$），则判为纯合变异`1/1`。
3. 过滤高缺失率位点。剔除在全群体中基因型缺失率（Missing Rate）超过10%或20%（`--max-missing 0.8`或`0.9`）的位点，这类位点通常位于葡萄基因组的重复盲区或局部组装折叠区。
4. MAF过滤要看下游分析目的。如果下游用于群体结构、$F_{ST}$分化扫描或TE-GWAS分析，通常按最小等位基因频率（MAF）阈值`--maf 0.05`（大群体可放宽至`0.02`）滤除极低频与单例插入。如果下游目的是绘制展开位点频率谱（uSFS）或计算Tajima's $D$ 以检验纯化选择，则不能进行MAF过滤，必须保留单例和低频位点。
5. 排查异常杂合位点并标注变异极性。检查是否存在于全群体95%以上个体中均表现为`0/1`的异常位点，此类位点多由旁系同源片段重复混叠造成，应予剔除。同时在VCF的`INFO`字段中清晰标注该位点属于`NONREF`（非参考插入）还是`REFABS`（参考缺失），以便后续按第8.2.4节要求开展参考偏倚分层检验。

过滤完成后即可输出标准VCF文件。将群体TIPs整理为`grape_pop_TIPs.filtered.vcf.gz`后，可直接用于`vcftools`、`bcftools`、`plink`以及EMMAX/GEMMA等群体遗传学与GWAS软件分析。

### 11.3.3 多态性TIPs的基因位置注释与群体/表型分化候选位点筛选

拿到高质量群体TIPs基因型矩阵后，下一步要筛出有功能潜力的位点。在成千上万个多态性转座子中，重点寻找落在关键基因调控区或编码区，且在特定地理群体或表型分组（例如红皮葡萄 vs 白皮葡萄、野生葡萄 vs 栽培葡萄）之间呈现出明显频率分化的位点。筛选分两步进行。

第一步是按基因结构注释插入位置。利用`bedtools`[待确认]将葡萄基因注释文件`PN40024.gene.gff3`拆分为互斥的功能区室BED文件，按功能影响优先级通常划分为外显子（Exon/CDS）、内含子（Intron）、启动子区（Promoter，常规定义为转录起始位点TSS上游2 kb区间）、下游调控区（Downstream，终止位点下游2 kb）以及远端基因间区（Intergenic）。随后将群体TIPs坐标与这些功能区室取交集，为每个TIP标注基因位置标签与最近邻基因ID：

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

第二步计算群体或表型组间的分化指标。若要在葡萄重测序群体中筛选与特定表型（例如红皮品种群 `red_cultivars.txt` 与白皮品种群 `white_cultivars.txt`）或驯化分化（野生葡萄 `sylvestris.txt` 与栽培葡萄 `vinifera.txt`）高度关联的候选TIP位点，可直接使用`vcftools`[待确认]计算每个TIP位点的Weir-Cockerham $F_{ST}$ 以及两组的等位基因频率差（$\Delta \text{AF}$）：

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

随后在R或Python中联合单点 $F_{ST}$、$\Delta \text{AF}$ 与上一步的基因位置注释表进行筛选。筛选时先设定严格的经验分化阈值（例如全基因组 $F_{ST}$ 排名前1%的极值位点，且两组等位基因频率差 $\vert{}\Delta \text{AF}\vert{} \ge 0.5$），优先保留落在启动子区、外显子或第一内含子内的高度分化TIPs，再结合目标基因的功能注释（如GO/KEGG富集分析或已知调控通路）锁定核心候选位点。实操中可用已知位点做检验。例如，在红皮与白皮葡萄的对比分析中，2号染色体*VvmybA1*基因启动子区对应的*Gret1*参考缺失/插入多态性位点（doi:10.1126/science.1095011）通常会以极高的 $F_{ST}$ 排在全基因组前列，常作为检验整套TIPs流程灵敏度与准确性的阳性对照。

### 11.3.4 基于IGV的候选TIPs人工读长证据核验与假阳性排除

湿实验验证前，候选位点必须人工核验。无论自动检测流程算出的统计 $P$ 值或 $F_{ST}$ 多显著，在将候选TIP位点写入论文结论或投入PCR与基因编辑验证之前，都应使用基因组浏览器（如IGV，Integrative Genomics Viewer）[待确认]检查其原始读长证据。直接查看BAM比对视图，往往几秒钟就能发现自动软件难以察觉的复杂假阳性。

第一步是加载数据并调整显示设置。打开IGV桌面客户端，依次导入四类文件：配套`.fai`索引的葡萄参考基因组`PN40024.clean.fa`、基因注释轨道`PN40024.gene.gff3`、精修转座子注释轨道`PN40024.TEanno.curated.gff3`，以及从分化两组中各挑选3至5个代表性样本的去重比对文件（`*.dedup.bam`及`.bai`索引），例如3份阳性携带者（`1/1`或`0/1`）与3份阴性对照（`0/0`），上下并排展示以便直观对比。

随后调整BAM轨道的三项显示设置。右键单击BAM轨道，勾选View as pairs，以配对形式查看双端读长以便观察异常跨度；勾选Color alignments by -> insert size and pair orientation，按插入片段大小与配对方向着色，此时正常比对读长呈灰色，插入片段异常偏大的读长呈红色，跨染色体比对的读长按目标染色体显示不同彩色；并在IGV偏好设置中开启Show soft-clipped bases，使跨越断点的分裂读长末端显示出彩色碱基条带。

第二步识别真阳性TIPs特征。将IGV视图定位到候选位点上下游各1 kb至2 kb窗口内，先看真实非参考插入（Non-reference TIP）的表现。在插入断点的精确单碱基位置上，阴性对照样本（`0/0`）是一片平缓、连贯的灰色正常读长；阳性样本（`1/1`或`0/1`）则在断点处出现一道垂直对齐的彩色软裁剪边界（soft-clipped cliff），断点左侧读长的右端整齐裁剪，断点右侧读长的左端整齐裁剪，放大至单碱基视图可见左右两条裁剪边界之间存在一段约2至9 bp（如LTR为5 bp）的TSD重叠区。同时，断点左侧约300至500 bp范围内聚集着一簇右向（`+`）的彩色异常配对读长，其配对端比对到了其他染色体的同源转座子拷贝上，断点右侧聚集着一簇左向（`-`）的彩色异常配对读长；整个窗口的背景覆盖深度平稳正常，且锚定读长均为实心着色，表明比对质量 $\text{MAPQ} > 0$，属于唯一比对。

参考缺失的特征同样明确。检查真实参考缺失（Reference TIP）时，定位到参考注释轨道上某条已标注转座子（如*Gret1*）的全长区间。在纯合缺失样本（`1/1`）中，整个转座子内部区域的覆盖深度条（Coverage track）会陡降至0，杂合缺失样本（`0/1`）则降至两侧正常背景深度的一半。跨越该转座子左右边界的配对读长呈现红色连线，表明插入片段跨度异常增大并跨过了被缺失的转座子，且在转座子5'端和3'端精确边界处可见整齐的缺失型分裂读长。

第三步是排查四类常见假阳性。如果在IGV视图中看到以下任意一种异常画面，应直接将该候选位点判为假阳性剔除：

1. 局部覆盖深度异常升高。如果候选位点周围的背景测序深度突然升高至全基因组平均深度的3倍、5倍甚至10倍以上，同时布满杂乱的杂合SNP，表明参考基因组在此处发生了串联重复或片段重复的组装折叠，所谓TIP只是旁系同源序列错配的产物。
2. 支持读长以白色空心框为主。在IGV中，唯一比对失败（$\text{MAPQ} = 0$）的多重比对读长默认显示为白色空心框。如果支撑某个候选插入的DRP或SR读长几乎全是白色空心框，说明该位点处于高重复盲区，读长归属并不可靠。
3. 软裁剪杂乱且缺乏TSD对齐。真实插入的软裁剪碱基在单碱基位置上高度整齐。如果软裁剪零散分布在几十bp的区间内，且裁剪出的序列是一长串单碱基重复（如`AAAAAAA...`或`ATATAT...`），则属于简单微卫星长度多态性或测序末端质量衰减，不是转座子插入。
4. 参考缺失区深度未降反乱。如果在所谓参考缺失位点内部，覆盖深度没有整齐陡降，反而高高低低布满大量白色空心读长与密集错配，通常说明远缘野生葡萄样本此处并没有发生转座子缺失。这一现象往往源于该转座子序列与参考基因组高度分化导致短读长比对失败，即第8.2.4节所述的比对衰减假象。

## 本章参考文献

- doi:10.1093/hr/uhad061
- doi:10.1186/s13059-019-1905-y
- doi:10.1186/1471-2105-9-18
- doi:10.1093/nar/gkm286
- doi:10.1104/pp.17.01310
- doi:10.1073/pnas.1921046117
- doi:10.1093/nar/gky730
- doi:10.1126/science.1095011

---

## 补充图（开放来源与机制示意）

![OA ch11 avena centromere 2026 fig1 centromeric ltr distribution age](../figures/external_20261224/OA_ch11_avena_centromere_2026_fig1_centromeric_ltr_distribution_age.png)

*染色体分布 + 插入年龄。Fig. 1 from Wehrkamp et al., Genome Biol 2026. https://doi.org/10.1186/s13059-026-04127-6. CC BY 4.0.*
来源：Wehrkamp CM, Heuberger M, Wicker T. Genome Biol 2026. DOI: https://doi.org/10.1186/s13059-026-04127-6 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC13270711/ (Fig. 1。原图注开头：Distribution of centromere specific retrotransposons in A. sativa OT3098.)；许可：CC BY 4.0。

![OA ch11 majec 2026 fig2 tetranscripts telescope concordance](../figures/external_20261224/OA_ch11_majec_2026_fig2_tetranscripts_telescope_concordance.png)

*基准比较（散点图）。Figure 2 from Lim et al., Bioinformatics 2026. https://doi.org/10.1093/bioinformatics/btag737. CC BY 4.0.*
来源：Lim TY, Firestone AJ. Bioinformatics 2026. DOI: https://doi.org/10.1093/bioinformatics/btag737 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC13676384/ (Figure 2。原图注开头：Mechanistically distinct gene-aware TE quantification platforms agree and contrast with TE-only feature space quantification.)；许可：CC BY 4.0。

![OA ch11 scte 2021 fig4 tabula muris celltype TE umap](../figures/external_20261224/OA_ch11_scte_2021_fig4_tabula_muris_celltype_TE_umap.png)

*单细胞 TE 表达（UMAP）。Fig. 4 from He et al., Nat Commun 2021. https://doi.org/10.1038/s41467-021-21808-x. CC BY 4.0.*
来源：He J, Babarinde IA, Sun L, Xu S, Chen R, Shi J, Wei Y, Li Y, Ma G, Zhuang Q, Hutchins AP, Chen J. Nat Commun 2021. DOI: https://doi.org/10.1038/s41467-021-21808-x ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC7935913/ (Fig. 4。原图注开头：Class-specific expression of TEs in somatic cells.)；许可：CC BY 4.0。

![OA ch11 solote 2022 fig4 2cell stage TE umap heatmap](../figures/external_20261224/OA_ch11_solote_2022_fig4_2cell_stage_TE_umap_heatmap.png)

*单细胞 TE 表达（UMAP + 热图）。Fig. 4 from Rodríguez-Quiroz et al., Commun Biol 2022. https://doi.org/10.1038/s42003-022-04020-5. CC BY 4.0.*
来源：Rodríguez-Quiroz R, Valdebenito-Maturana B. Commun Biol 2022. DOI: https://doi.org/10.1038/s42003-022-04020-5 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC9537157/ (Fig. 4。原图注开头：SoloTE analysis results during the murine embryonic 2-cell stage.)；许可：CC BY 4.0。

![P ch07 noirlab server racks](../figures/external_20261224/P_ch07_noirlab_server_racks.jpg)

*NOIRLab 总部机房里的服务器机架（美国亚利桑那州图森）。图片：NOIRLab/NSF/AURA/T. Slovinský，CC BY 4.0，来自 Wikimedia Commons。*
来源：[File:NOIRLab HQ Server Racks (6V6A0395-CC).jpg](https://commons.wikimedia.org/wiki/File:NOIRLab_HQ_Server_Racks_(6V6A0395-CC).jpg)；许可：CC BY 4.0。

