# 第7章 转座子的检测、从头注释与文库构建

## 7.1 基于同源与基于结构的从头预测原理

### 7.1.1 三大检测策略的原理与适用边界

拿到一条新组装的真核生物基因组序列（例如长达约500 Mb的栽培葡萄基因组），首要任务是标定其中哪些区段属于转座子，并判定它们归属的超家族和家族。经过三十年的算法发展，全基因组转座子检测形成了三类主要策略：基于同源比对（homology-based）、基于从头重复序列聚类（*de novo* repeat clustering）以及基于结构特征预测（structure-based）。三者各有适用边界。任何单一方法都无法独立完成高质量的全基因组注释。

第一类是基于同源比对的检测策略。该策略将目标基因组序列与已知转座子参考文库（如Repbase、Dfam或物种特异性一致性文库）做局部序列比对，超过特定打分阈值的匹配区域即被判定为对应家族的转座子拷贝。这一策略的代表工具是RepeatMasker[待确认]。RepeatMasker在底层调用搜索引擎（如RMBlast、Cross_Match、ABBlast，或针对Dfam轮廓隐马尔可夫模型的HMMER/nhmmer），配合按不同GC含量区段优化的替代打分矩阵，既能识别完整拷贝，也能捕获高度碎片化、严重退化甚至仅存数十bp残骸的古老拷贝。同源比对完全依赖参考文库。参考库中不存在的物种特异性新家族无法通过该方法发现。正如第2.3.3节所述，若直接用公共数据库对非模式植物（如葡萄属野生种）做同源屏蔽，大量谱系特异的年轻转座子会被漏检。

第二类是从头重复序列聚类策略。该策略不依赖外部参考数据库，也不预设转座子结构模型，只基于转座子在基因组中以多拷贝形式重复出现这一统计事实。其代表性框架是RepeatModeler（最新为RepeatModeler2，doi:10.1073/pnas.1921046117），底层整合了RECON[待确认]和RepeatScout[待确认]两大算法。RECON先对基因组做全对全局部自比对（self-alignment），随后依据比对端点的聚集规律，运用图论聚类算法将相互重叠的高频匹配片段切分并归类为不同重复序列家族，对处理边界不齐的复合重复有一定优势。RepeatScout则采用基于高频*k*-mer种子延伸的贪心策略：它先统计基因组中所有长度为 $l$ 的短寡核苷酸（*l*-mer）频次，选取高频种子作为起点向左右两侧逐碱基同步延伸，只要覆盖该位置的拷贝数与一致性得分高于阈值就继续延伸，直至到达重复序列边界并直接输出该家族的一致性序列。

从头聚类的优势在于不预设元件类型。无论目标元件是LTR、LINE、SINE还是结构特殊的新型重复，只要在基因组中拷贝数足够多，就能被捕获。但这一策略的边界缺陷同样突出：对于低拷贝转座子家族（例如仅存1至3个拷贝的年轻家族），因无法达到频次阈值而直接漏检；同时，由于缺乏生物学结构约束，聚类软件常将多拷贝宿主蛋白质编码基因家族（如植物NLR抗病基因、组蛋白基因）、串联卫星重复甚至跨片段的嵌套嵌合体合并为单个重复家族，且输出的一致性序列常存在严重的末端截短或过度延伸，必须经过后续分类与精修。

第三类是基于结构特征的从头预测策略。该策略直接将第3章与第4章总结的转座子分子生物学结构规则编码为计算机搜索算法，不依赖拷贝数高低，也不依赖外部同源库。只要基因组中存在哪怕唯一一个结构完整的拷贝，算法就能依据其序列几何特征（如成对同向LTR、末端反向重复TIR、保守末端二核苷酸、特征长度的TSD、PBS/PPT以及保守蛋白编码域）将其定位。结构预测能直接获得边界精确到单碱基的完整自主型或非自主型元件，但对发生内部缺失、5'端截短、嵌套打断或古老退化的碎片化拷贝几乎没有检出能力。

![Which tools for which question](../../figures/guide/te_question_to_tools_v2.png)

*图：从问题出发找工具：粗体为本仓库默认工具，其余为对应目录小节中的例子。名称、角色和所属小节都与 `catalog/SOFTWARE_AUTHORITY.tsv` 核对过；每个工具的论文、实验室和权威度见 README 的“按分析步骤划分的软件”各表。示意图，为本仓库绘制；可编辑 SVG：[`te_question_to_tools_v2.svg`](../../figures/guide/te_question_to_tools_v2.svg)。*

### 7.1.2 代表性结构预测工具的算法核心

不同转座子目的分子结构差异很大。针对LTR反转录转座子、TIR DNA转座子和Helitron，生物信息学家分别开发了专门的结构预测工具，理解这些核心工具的底层算法有助于在实践中合理调参并排查假阳性。

在全基因组完整LTR反转录转座子的从头搜索中，LTR_FINDER（doi:10.1093/nar/gkm286）与LTRharvest（doi:10.1186/1471-2105-9-18）是植物基因组学最常用的两款工具。两者都从寻找相距一定距离（通常1 kb至15 kb）、长度在合理区间（通常100 bp至5 kb）、方向相同且序列高度相似的成对重复序列起步。但它们的底层索引和校验各有侧重。LTRharvest基于增强后缀数组（enhanced suffix array）对全基因组建立索引，能在线性或近线性时间内搜寻所有满足最小种子长度（maximal exact repeats）的成对候选LTR，随后向两侧延伸比对以确定完整LTR区间，并检查两端外侧是否存在4至6 bp的TSD及保守的`TG...CA`末端基序（doi:10.1186/1471-2105-9-18）。它运行速度快、灵敏度高，但默认输出的原始候选集中包含高比例假阳性，例如相邻的串联重复或随机相似片段。

LTR_FINDER同样利用精确匹配种子寻找成对LTR，并内置了更为丰富的生物学特征打分模块。除搜索`TG...CA`边界和TSD外，它还内置真核生物tRNA数据库以预测引物结合位点（PBS），搜索3'-LTR上游的多聚嘌呤区（PPT），并可结合蛋白域比对定位RT、INT和RH核心酶区（doi:10.1093/nar/gkm286）。单线程版在大型基因组上耗时较长。因此实践中常使用其并行加速封装版本（LTR_FINDER_parallel）[待确认]。

LTRharvest与LTR_FINDER虽能找出绝大多数潜在完整LTR候选体，但在复杂植物基因组上的原始输出假阳性率常高达50%至80%。2018年，Ou和Jiang开发了LTR_retriever（doi:10.1104/pp.17.01310），大幅提高了植物LTR注释的质量基准。该工具本身不从头扫描全基因组。它作为下游整合与过滤引擎，接收LTRharvest和LTR_FINDER的合并候选集，并依次施加四道生物学过滤：第一道严格校验两端LTR的`TG...CA`（及少数已知非经典变体）二核苷酸边界，并精确比对紧邻边界外侧的4至6 bp TSD；第二道计算候选序列内部的简单重复与串联重复占比，剔除被误判为成对LTR的着丝粒卫星阵列或串联基因簇。

第三道过滤采用侧翼序列延伸比对（flanking alignment）。这是滤除假阳性的关键步骤。如果两个相邻的同向重复序列实际上是一个更长串联重复单元的一部分，而非独立LTR转座子，那么提取5'-LTR上游和3'-LTR下游的宿主侧翼序列做比对时，二者通常也会高度相似；而对于真实LTR转座子，除极短的TSD外，5'上游和3'下游的宿主基因组背景序列应当互不相似。通过检测侧翼序列是否存在异常延伸同源性，LTR_retriever能够剔除绝大多数由串联重复和片段重复引发的假阳性（doi:10.1104/pp.17.01310）。第四道则结合蛋白域数据库区分*Copia*、*Gypsy*与未知LTR，并基于过滤后的高置信度完整LTR构建非冗余LTR文库。

与长达数kb、特征鲜明的LTR不同，TIR DNA转座子（尤其是短小的MITEs）的TIR长度变化极大，从10 bp到数百bp不等，且五大超家族（*hAT*、*Mutator*、*CACTA*、*PIF/Harbinger*、*Tc1/Mariner*）的TSD和末端特征各异。这增加了统一识别的难度。TIR-Learner[待确认]将同源比对、从头结构搜索与深度学习分类结合起来：一方面与已知植物TIR参考库做同源比对以识别保守家族，另一方面利用GRF（Generic Repeat Finder）等工具在全基因组从头搜索所有符合长度与错配要求的反向重复对及其侧翼TSD，最后将提取出的TIR和TSD序列特征编码输入预训练神经网络分类模型，判定其所属的五大TIR超家族并过滤大量随机回文序列假阳性[待确认]。

如第4.3.4节所述，Helitron缺乏TIR和TSD，仅凭`5'-TC`、`3'-CTRR`和短发夹很难用常规比对识别。HelitronScanner[待确认]摒弃了简单的碱基精确匹配，利用已知高质量植物Helitron的5'端和3'端训练集，构建了局部互补可变阶马尔可夫模型（local combinational variable-order Markov model，LCV）。该模型不仅评估最外侧的`TC`和`CTRR`碱基，还综合学习距离末端数十bp范围内高阶寡核苷酸组合的统计概率分布与发夹结构特征，分别在全基因组扫描高得分的5'端和3'端候选位点，再将相距在合理区间内（通常500 bp至20 kb）的5'与3'位点配对输出[待确认]。但其末端序列的信息熵偏低。因此HelitronScanner的原始输出仍须经过后续的多拷贝同源验证与假阳性过滤。

### 7.1.3 碎片化拷贝、嵌套插入与低拷贝家族下的敏感度与特异度权衡

转座子检测中不存在检出率达到100%且假阳性率为0%的单一方法。不同基因组学场景都在检验三大策略在敏感度（sensitivity，减少漏检）与特异度（specificity，减少误报）之间的权衡。两者往往此消彼长。

面对碎片化拷贝（fragmented copies），例如被非法重组削减至仅剩300 bp的古老LTR残片或发生严重5'端截短的LINE拷贝，基于结构特征的预测工具敏感度几乎为零。原因在于完整边界和TSD早已丧失。从头聚类工具（如RepeatModeler）遇到高度分化且拷贝数分散的碎片时，也容易将其切分为互不相连的碎块。在这类场景下，只有基于同源比对的RepeatMasker配合高质量物种特异性一致性文库或Dfam profile HMMs，才能保持较高的敏感度，将这些古老残片识别出来。

面对嵌套插入（nested insertions），即年轻转座子B插入古老转座子A内部，结构预测工具通常能识别内层完整的年轻元件B，却会漏掉被打断成两半的外层元件A，因为A的两端LTR间距被B撑大而超出预设的最大内部长度阈值，或者内部编码区被B割裂。更棘手的是，从头聚类工具（如RECON/RepeatScout）遇到高频重复出现的A+B复合嵌套结构时，容易将A和B错误拼接为一条嵌合一致性序列，在后续同源屏蔽中引发严重的跨超家族误标。常规解法是由内而外逐层注释。先识别并屏蔽内层年轻完整元件，再将剩余被割裂的外层片段按方向和坐标拼接还原。

面对低拷贝家族（low-copy families），例如刚刚经水平转移进入基因组、或仅存1至2个活跃拷贝的年轻元件（如葡萄基因组中某些仅在特定单倍型或芽变系中存在的稀有活跃拷贝），从头重复序列聚类工具（RepeatScout/RECON）几乎必然漏检。它们依赖高频重复统计信号。结构预测工具（LTR_retriever、TIR-Learner）不看拷贝数，只检查单拷贝自身的结构完整度，因此在低拷贝场景下仍能保持较高敏感度。

实际注释通常将三类方法串联使用。先用结构预测和从头聚类构建覆盖完整拷贝与高拷贝家族的物种特异性文库，再用基于同源比对的RepeatMasker扫描全基因组，兼顾建库特异度与碎片化拷贝、嵌套拷贝的检出敏感度。

### 7.1.4 软屏蔽与硬屏蔽及其对下游基因结构注释的影响

完成全基因组转座子注释后，常规步骤是对参考基因组FASTA序列做重复序列屏蔽（repeat masking），供下游蛋白质编码基因结构注释（如BRAKER3、AUGUSTUS、MAKER等流程）使用。屏蔽分为硬屏蔽与软屏蔽两种形式。硬屏蔽（hard-masking）将基因组FASTA序列中所有被注释为转座子或重复序列的碱基（`A`、`T`、`C`、`G`）直接替换为未知碱基符号`N`（或`X`），从物理上抹去这些区域的序列信息，下游任何基因预测软件都无法在`N`区寻找开放阅读框或剪接位点。软屏蔽（soft-masking）则保留原始碱基字母不变，仅将被注释为转座子或重复序列的区域由大写字母（`A/T/C/G`）转换为小写字母（`a/t/c/g`）。支持软屏蔽的现代基因预测算法（如AUGUSTUS、GeneMark-ETP/BRAKER3）在读取小写字母区域时并不直接禁止预测，而是对其施加一定的隐马尔可夫模型（HMM）惩罚权重，避免在该区域启动新的外显子预测，同时允许来自转录组（RNA-seq）或同源蛋白的强证据覆盖小写区域，从而保留跨越转座子内含子甚至包含转座子衍生外显子的真实基因模型。

当代植物基因组注释实践中通常优先采用软屏蔽，硬屏蔽则应谨慎使用。屏蔽方式会直接影响下游基因预测结果。首先是屏蔽不足（under-masking）引发的基因数量虚高与假基因污染。如果转座子注释不完整（例如仅用公共库屏蔽而漏掉大量葡萄特异的年轻LTR和DNA转座子），自主型转座子内部编码的*gag*、*pol*（逆转录酶、整合酶）和转座酶开放阅读框就会暴露在基因预测软件面前。从头基因预测算法无法区分转座子蛋白与宿主蛋白，会将成千上万个转座子内部编码区误预测为宿主蛋白质编码基因，导致基因总数异常膨胀（例如原本约3万个基因的植物被预测出5万至6万个基因），污染下游的基因家族扩张收缩分析与功能富集分析。

其次是过度屏蔽（over-masking）引发的宿主真实基因丢失。如果转座子一致性文库未经严格精修，混入了宿主多拷贝基因家族（如植物基因组中成簇扩增的NLR抗病基因、细胞色素P450、F-box或组蛋白基因）或大量假阳性Helitron，在执行硬屏蔽后，这些宿主编码基因会被直接替换为`NNN...`，导致基因组注释的BUSCO完整性评分明显下降，甚至在抗病育种研究中丢失关键的候选抗病基因。软屏蔽可缓解轻度过度屏蔽的影响。只要有RNA-seq或近缘物种蛋白同源证据支持，基因预测软件仍能将小写字母区内的真实抗病基因挽救回来。

第三是基因内含子区转座子对基因模型完整性的影响。高等植物（尤其是葡萄、玉米等中等及大型基因组植物）的许多真实蛋白质编码基因内部，内含子长达数kb甚至十数kb，且常嵌有完整的LTR转座子或MITEs。硬屏蔽有时会导致基于种子匹配的剪接比对工具在跨越超长`N`区时发生断裂，把一个完整长基因错切为两个残缺短基因。软屏蔽能避免这类断裂。配合长读长或短读长转录组比对证据，软屏蔽可以完整保留长内含子基因的剪接结构。

## 7.2 整合注释流程与高质量一致性文库构建

### 7.2.1 整合注释流程（以EDTA为例）的模块串联逻辑

单一算法各有短板，手动逐个运行十余款独立软件又面临格式转换繁琐、版本冲突和边界重叠难消解等工程问题，转座子学界因此发展出了自动化的整合注释流程（integrated pipelines）。在高等植物基因组学领域，Ou等人于2019年开发的EDTA（Extensive *de-novo* TE Annotator，doi:10.1186/s13059-019-1905-y）经过系统基准测试，模块化结构清晰，对水稻、玉米及木本植物基因组适配良好，已成为应用最广泛的植物转座子自动化注释流程之一。理清EDTA的模块串联逻辑，才能在使用时明确每一步的输入与过滤依据。整个流程分为四个连续阶段。按执行顺序，它依次完成分亚类独立预测、逐级去污染与冲突消解、补充性从头聚类以及全基因组同源屏蔽（doi:10.1186/s13059-019-1905-y）。

第一阶段是各主要转座子亚类的独立结构预测（Raw prediction）。EDTA并行启动三条结构预测分支。LTR分支联合调用LTRharvest与LTR_FINDER_parallel扫描全基因组，将合并结果送入LTR_retriever（doi:10.1104/pp.17.01310）做严格的边界、TSD和侧翼比对过滤，产出高置信度的完整LTR候选集。TIR分支调用TIR-Learner，结合反向重复搜索与机器学习分类，鉴定五大超家族的TIR DNA转座子与MITEs。Helitron分支调用HelitronScanner，预测候选的滚环复制DNA转座子。

第二阶段是基础过滤与跨亚类冲突消解（Filtering & Conflict resolution）。这是整合流程最关键的一环。不同结构预测软件常在染色体的同一段坐标上给出互相矛盾的预测，例如完整LTR转座子的内部序列可能被HelitronScanner误判为Helitron，或者两个相邻的TIR元件被误连成一个大LTR。EDTA依据各算法在基准测试中的可靠性优先级，建立交叉过滤与层级消解机制：先对TIR和Helitron原始候选集施加长度过滤、简单串联重复过滤以及全基因组多拷贝同源支持检验，剔除大量孤立假阳性；随后执行跨类冲突清洗，以高置信度LTR文库屏蔽TIR和Helitron候选集中的LTR片段污染，再用高置信度TIR文库清洗Helitron候选集，防止嵌套插入或嵌合片段造成跨类错分；最后将候选转座子文库与蛋白质编码序列（CDS）数据库比对，剔除误判的宿主蛋白质编码基因。

第三阶段是残余重复序列的补充性从头聚类（Optional RepeatModeler rescue）。仅靠结构预测无法覆盖全部重复序列。第一阶段仅覆盖LTR、TIR和Helitron，会遗漏非LTR反转录转座子（LINE和SINE）以及高度退化、已丧失完整结构的古老家族。为此，EDTA（doi:10.1186/s13059-019-1905-y）将前两阶段构建的高置信度结构文库用于初步屏蔽基因组，再对剩余未屏蔽区域运行RepeatModeler（该工具家族的后续更新版本为2020年发表的RepeatModeler2，doi:10.1073/pnas.1921046117，现今流程中亦常直接调用），专门检出残留的LINE、SINE及古老高拷贝重复家族，经去冗余和蛋白域分类后并入最终一致性文库。

第四阶段是全基因组同源注释与汇总（Whole-genome annotation）。这一步负责产出最终注释文件。EDTA将汇总并去冗余后的物种特异性非冗余一致性文库（`*.TElib.fa`）交由RepeatMasker对目标基因组做全基因组同源扫描，再结合第一阶段检出的完整结构注释（`*.intact.gff3`）做坐标整合与重叠消解，最终输出包含完整拷贝与碎片化拷贝的全基因组转座子注释文件（GFF3）及各超家族占比汇总表（doi:10.1186/s13059-019-1905-y）。

![EDTA pipeline](../illustrated_v3_p2d/figures/ou2019_edta_fig5.png)

*图：EDTA 流程：先分别找出并过滤 LTR、TIR 与 Helitron 候选，遮盖基因组后把其余部分交给 RepeatModeler，最后汇成分类文库。原图未修改，引自 Ou S、Su W、Liao Y 等（2019），Benchmarking transposable element annotation methods for creation of a streamlined, comprehensive pipeline，Genome Biology 20:275，Fig. 5，doi:10.1186/s13059-019-1905-y，PMC6913007，许可 CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/)。图片文件与配图合订本所用的相同。*

![Earl Grey workflow](../../figures/guide/published/earlgrey_2024_fig1.jpg)

*图：Earl Grey 流程：基因组预处理，可选用 Repbase 或 Dfam 子集遮盖已知重复，运行 RepeatModeler，用 BEAT 延伸一致性序列，可选用 CD-HIT-EST 去冗余，建成 TE 文库，再经 RepeatMasker、LTR_FINDER 和 rcMergeRepeats 得到 BED 与 GFF3 注释及汇总图。粉色框为可选步骤。原图未修改，引自 Baril T、Galbraith J、Hayward A（2024），Earl Grey: a fully automated user-friendly transposable element annotation and analysis pipeline，Molecular Biology and Evolution 41:msae068，Fig. 1，doi:10.1093/molbev/msae068，PMC11003543，许可 CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/)。*

### 7.2.2 一致性序列文库构建的关键技术步骤

无论使用EDTA、RepeatModeler2还是自建注释流程，决定最终全基因组注释精度的主要瓶颈始终是非冗余一致性序列文库（non-redundant consensus TE library）的质量。构建高质量文库通常包含四个步骤。

第一步是多拷贝提取与多序列比对（MSA）。给定初步预测的转座子候选种子序列，先用BLASTN在目标基因组中搜寻高度相似的同源拷贝，通常按相似度 $\ge 80\%$、覆盖度达标筛选出最具代表性的10至30个拷贝。拷贝过多会拖慢比对并引入噪音。为防止原始种子存在末端截短，提取基因组拷贝时必须同时向每个拷贝的5'端和3'端各向外延伸一段侧翼序列（例如各延伸500 bp至2000 bp），随后使用MAFFT或MUSCLE对这批带侧翼的同源拷贝做多序列比对。

第二步是精确边界界定与延伸（Boundary extension & trimming）。这一步决定了共识序列能否覆盖全长。在多序列比对视图中，真实转座子内部区域在所有拷贝间呈现高度一致的碱基列；跨过真实物理边界进入宿主基因组侧翼后，不同拷贝因插入染色体的不同随机位置，序列立即失去同源性而变得杂乱无序。高度保守区与随机无序区之间清晰的分界线，就是该转座子家族真实的5'端和3'端边界。如果在延伸后的比对边缘仍能看到高度一致的保守列，说明原始种子被截短，需要继续迭代向外延伸并重新比对，直至抵达两侧的随机宿主背景区；最后切去随机侧翼和TSD，按多数投票原则（同时处理高突变CpG脱氨位点）生成全长一致性序列。

第三步是基于80-80-80原则的冗余聚类（Redundancy removal）。从不同预测模块或不同单倍型汇总而来的原始候选序列往往包含大量高度冗余的近似拷贝。为避免RepeatMasker在全基因组屏蔽时因参考库冗余而将同一插入位点切碎，必须使用CD-HIT-EST或VSEARCH等聚类工具去除冗余。在植物转座子建库中，常规操作参照Wicker的80-80-80规则（doi:10.1038/nrg2165），设置序列一致性阈值（例如在CD-HIT-EST中设`-c 0.8`，或针对近缘亚家族细分设`-c 0.9`至`0.95`；在VSEARCH中对应使用`--id`选项）、覆盖度阈值（在CD-HIT-EST中使用`-aS 0.8`限制较短序列覆盖度；在VSEARCH中对应使用`--query_cov`或`--target_cov`选项）以及最小长度阈值（`>= 80 bp`）。聚类参数需要权衡。过松的聚类（如80%）会将近期分化出的不同活性亚家族强行合并，降低年轻拷贝的注释精细度；过严的聚类（如98%）则会保留过多几乎相同的等位拷贝，增加下游计算负担。

第四步是蛋白质编码域验证与分类定级（Protein domain validation）。预测软件的初始标签不可盲信。对聚类保留的每条一致性序列，应使用TEsorter、RepeatClassifier或基于HMMER的GyDB/REXdb蛋白域数据库做六阅读框翻译与保守结构域扫描[待确认]。通过核查是否存在完整的*gag*、PR、INT、RT、RH（并依据INT与RT的先后顺序明确区分*Copia*与*Gypsy*）、DDE转座酶或Rep/Helicase结构域，既可将大量原本标为`Unknown`的一致性序列升级为明确的超家族，也能同时筛出不含任何转座子结构域、却带有宿主激酶或抗病蛋白结构域的假阳性污染条目。

### 7.2.3 半自动与手动精修的标准操作与典型误判排查

即使经过EDTA和蛋白域自动分类的多重筛选，全自动生成的转座子一致性文库在面对复杂植物基因组（尤其是高杂合木本植物如葡萄）时，仍难免存在10%至30%左右的缺陷条目。为获得高精度注释结果，学界通常引入半自动工具（如TEtrimmer、MCHelper、Earl Grey等）[待确认]配合专家手动精修（manual curation）[待确认]。手动精修的标准操作流程依次包括BLAST抽提拷贝、侧翼延伸与MAFFT比对、可视化检查（如AliView、Jalview与点阵图Dotplot）以及边界修剪与分类确认。这一过程主要清除四类常见误判。

第一类误判是截短末端与不完整共识（Truncated consensus）。这类缺陷常见于从头聚类结果。在RepeatModeler生成的文库中，一条8 kb的LTR反转录转座子常仅组装出中间3 kb的*pol*区，丢失了两侧LTR。通过多拷贝侧翼延伸比对，一旦在比对两端发现保守序列仍在延续，即可迭代延伸直至暴露出清晰的`TG...CA`边界和5 bp TSD，还原全长元件。

第二类误判是嵌合体拼接（Chimeric sequences）。当一个MITE或年轻LTR高频插入另一个古老转座子内部时，自动化聚类容易将二者拼接成一条虚假的嵌合序列。嵌合体在比对视图中容易辨认。在点阵图（self-dotplot）或多序列比对中，不同区段的拷贝覆盖深度会呈现明显的台阶状分布，例如前半段有50个拷贝覆盖，后半段骤降至仅3个拷贝覆盖，且交界处出现清晰的新TSD。精修时须依据覆盖度台阶和TSD边界，将嵌合体拆分为两个独立的转座子家族。

第三类误判是串联卫星重复与低复杂度序列混入（Satellite & simple repeat contamination）。着丝粒卫星DNA的单体常为150至180 bp，在基因组中以成千上万个头尾相连的串联阵列存在，容易被自动化工具误判为超长LTR或未知转座子。自比对点阵图可以快速区分二者。在自比对点阵图（self-dotplot）中，串联卫星重复呈现等间距平行斜线网格（格子状图案），而真实LTR反转录转座子仅在左上角和右下角呈现一对孤立的平行短斜线。在点阵图中看到规则平行网格后，即可判定为串联重复并将其移出转座子文库，单独归入串联重复或卫星库。

第四类误判是宿主多拷贝蛋白质编码基因家族误判（Host multi-copy gene contamination）。这类误判对下游基因注释的危害最大。高等植物（包括葡萄属植物）基因组中存在大量成簇串联扩增的多拷贝基因家族，最典型的是NLR（Nucleotide-binding site leucine-rich repeat）抗病基因家族、富含亮氨酸重复类受体激酶（LRR-RLK）、F-box基因、细胞色素P450以及组蛋白和泛素基因。由于这些基因在基因组中拥有数十至数百个高度相似的拷贝，RepeatModeler和HelitronScanner容易将其收入转座子文库。排查这类误判的标准操作是将候选一致性序列与剔除了转座子蛋白的植物标准蛋白质库（如UniProt/Swiss-Prot植物子集）做BLASTX比对：凡是显著匹配NLR（NB-ARC、LRR结构域）、蛋白激酶、转录因子等明确宿主基因结构域，且序列两端缺乏真实转座子特征边界（TIR/LTR/TSD）的条目，均须从转座子文库中剔除。如果一条真实转座子（如Pack-MULE或Helitron）内部确实捕获了一小段宿主基因外显子，则需谨慎判断其是否会误屏蔽原宿主功能基因，通常建议在软屏蔽模式下处理，或截除被捕获的宿主外显子区段后再用于屏蔽。

### 7.2.4 自动化流程与人工精修的成本收益平衡及优先级建议

在真实科研项目中，纯手工精修一条转座子一致性序列平均需要5至15分钟。对于包含3000至5000条候选家族的大型植物基因组或泛基因组而言，将每一条序列全部手工精修需要耗费数月人力。这对多数课题组并不现实。因此，比起追求100%全手工精修，根据研究目标分层安排精修优先级更具实用价值。

转座子在植物基因组中的拷贝数和碱基占比遵循典型的长尾分布（帕累托法则）。通常排名前5%至10%的高丰度转座子家族，就占据了全基因组转座子总碱基量的60%至80%以上；而排在长尾末端的数千个低丰度家族合计占比往往不足5%。精修投入应顺应这一分布规律。

对于常规单基因组组装与蛋白质编码基因注释（基础级需求），重点在于防止误屏蔽宿主基因并确保整体转座子占比准确。此时无需耗费精力精修长尾低拷贝家族。建议运行EDTA与TEsorter自动流程，将有限人工集中用于排查并剔除宿主多拷贝基因污染（尤其是NLR抗病基因）以及清理高丰度卫星重复混入，再配合软屏蔽服务下游基因注释。

对于跨物种比较基因组学与转座子演化动力学研究（进阶级需求），重点在于准确估算各超家族占比、LTR插入年代分布与演化历史。建议在EDTA和半自动精修工具（如TEtrimmer）的基础上，按全基因组碱基覆盖度从高到低排序，优先对累计贡献全基因组转座子碱基量前70%至80%的头部家族（通常仅需精修约100至300个核心家族）以及所有高丰度的`Unknown`家族做重点人工精修。这一步通常只需数天至一两周。投入这一工作量即可明显提升全基因组注释准确度，并大幅压低`Unknown`比例。

对于泛基因组转座子图谱、群体TIPs分析或特定表型机制解析（高精度需求），则要求精确到单碱基的插入断点、无歧义的家族归属与零嵌合干扰。这类场景对边界精度要求最高。除完成头部家族精修外，还须对所有在群体中表现出高频插入多态性（TIPs）的活跃年轻家族，以及位于目标候选基因（如葡萄*VvmybA*基因簇）上下游的局部转座子拷贝逐一做高标准手工精修与边界确证。

## 7.3 注释质量评估与跨基因组/泛基因组注释策略

### 7.3.1 LTR组装指数（LAI）的计算原理、判读标准与双重评估价值

在基因组测序与组装领域，长期以来最通用的完整性评估指标是BUSCO（Benchmarking Universal Single-Copy Orthologs）[待确认]。但BUSCO的覆盖范围有限。它仅评估基因组中高度保守的单拷贝蛋白质编码基因区，而在高等植物基因组中，编码基因区往往只占全基因组的5%至20%且序列复杂度高，即便早期二代短读长测序技术也很容易把基因区拼装完整（BUSCO评分轻松突破95%）；相比之下，占基因组40%至85%的重复序列与转座子区域仍可能高度碎片化，布满长达数万bp的测序间隙（gap，`N`区）。为填补重复区组装质量评估的空白，2018年，Ou、Chen与Jiang基于LTR_retriever框架提出了LTR组装指数（LTR Assembly Index，简称LAI，doi:10.1093/nar/gky730）。

LAI的计算思路很直接。完整的LTR反转录转座子全长通常在4 kb至15 kb之间，且两端带有高度相似的同向重复序列，是基因组组装中最容易发生折叠（collapse）或断裂的区域。如果重复区组装连续性极差，绝大多数完整LTR元件都会在组装过程中被截断成碎片，导致结构预测工具识别出的完整LTR拷贝比例极低；反之，在高质量长读长或T2T组装中，大量完整LTR元件得以连贯呈现。因此，LAI先定义原始LAI值（raw LAI）为全基因组中完整LTR反转录转座子总长度占全部LTR反转录转座子（包括完整拷贝、solo-LTR及碎片化拷贝）总长度的百分比（doi:10.1093/nar/gky730）：

$$\text{raw LAI} = \frac{\text{完整LTR反转录转座子总长度}}{\text{全基因组所有LTR反转录转座子总长度}} \times 100\%$$

不同物种的LTR演化历史各异。某些物种在近期经历了剧烈的LTR爆发，完整LTR的天然比例本来就高；另一些物种（如长期未发生近期爆发的古老基因组）中，绝大多数LTR早已因年代久远而退化或重组为solo-LTR，即便组装达到端粒到端粒水平，其raw LAI值也会天然偏低。为消除物种间LTR演化年龄与周转速率差异带来的系统偏倚，LAI算法引入了基于全基因组LTR平均序列一致性的校正模型，将raw LAI标准化为可跨物种横向比较的校正LAI值（doi:10.1093/nar/gky730）。

LAI据此划定了三档质量标准。基于对大量不同测序技术组装植物基因组的系统基准测试（doi:10.1093/nar/gky730），草图级（Draft quality）对应 $\text{LAI} < 10$，表明基因组重复序列区域存在严重的组装碎片化或折叠缺失，多见于早期二代短读长组装；参考级（Reference quality）对应 $10 \le \text{LAI} < 20$，表明基因间区与重复区具有较好的连续性，能够满足常规比较基因组学与转座子演化分析需求；黄金级（Gold quality）对应 $\text{LAI} \ge 20$，表明重复序列区域（包括大量嵌套LTR与近着丝粒区）达到了很高的组装连续性，常见于基于PacBio HiFi、ONT超长读长构建的高质量参考基因组或T2T组装。

这一指标同时具备双重评估价值。它既衡量基因组重复区的组装连续性，也检验LTR转座子注释的完整性。如果同一个高质量HiFi组装的葡萄基因组在某次注释运行中算出的LAI值异常偏低（例如低于10），研究者除检查基因组组装质量外，还应立即核查LTR注释流程是否出现参数错误、LTR_retriever是否被意外跳过，或同源屏蔽文库是否严重缺失。

使用LAI时还需注意其适用边界。其计算高度依赖基因组中存在足够数量的LTR反转录转座子，通常要求全基因组LTR总占比不低于5%，且完整LTR占比不低于0.1%（doi:10.1093/nar/gky730）。对于LTR含量极低的微型基因组（如部分绿藻、真菌）或极度缺乏近期LTR爆发的特殊物种，LAI可能出现计算失效或严重低估，此时不应机械套用黄金级阈值。

### 7.3.2 转座子注释质量的多维定量评估指标

单一总占比无法反映注释质量。仅凭全基因组转座子总占比为48.5%这样一个孤立数字，无法判断一份转座子注释是否准确，还是混杂了大量假阳性。在当代植物基因组学中，全面评估转座子注释质量，需要从完整性、分类精度、结构连续性与宿主基因安全性几个维度建立定量指标体系。

第一项指标是未分类比例（Unknown / Unclassified proportion），即全基因组转座子总碱基量（或一致性文库条目数）中标为`Unknown`、`LTR/unknown`或`XXX`的比例。高未分类比例通常是文库缺陷的信号。若`Unknown`超过转座子总量的20%至30%，多半说明自动化流程缺乏蛋白域分类，或文库存在大量截短碎片与嵌合体。经过良好整合注释与头部家族精修的被子植物基因组（包括葡萄），通常能将完全未知的`Unknown`比例压低至全基因组转座子总量的5%至10%以下。

第二项指标是完整拷贝占比与长度分布特征（Intact copy ratio & length profile）。分别统计各主要超家族（*Gypsy*、*Copia*、TIR、Helitron）中具备完整边界的结构拷贝占比，并绘制注释特征的长度分布直方图。如果完整LTR的平均长度集中在5 kb至12 kb、MITEs集中在150 bp至500 bp，说明结构预测与边界修剪正常；反之，如果*Helitron*的预测长度呈杂乱的极端分布，或者几乎全由孤立单拷贝构成，则提示存在严重的假阳性膨胀。长度分布能直观暴露异常预测。

第三项指标是片段化程度与注释连续性（Fragmentation level），衡量RepeatMasker在全基因组屏蔽时是否将完整转座子切得过于零碎。常用指标包括所有转座子注释条目的平均长度、长度N50以及单个一致性序列在基因组上的平均匹配覆盖度。文库冗余会直接加剧片段化。如果一致性文库中混杂了大量高度冗余的截短条目，RepeatMasker会在同一个真实转座子位点上交替拼贴出七八段相互重叠的短匹配，导致注释条目总数虚高数倍而平均长度骤降。

第四项指标是与蛋白质编码基因外显子的异常重叠率（Abnormal overlap with coding exons），用于检验转座子文库是否发生宿主基因污染（over-masking）。将转座子注释GFF3文件与高质量宿主蛋白质编码基因注释（特别是BUSCO保守单拷贝直系同源基因的外显子区）做坐标交集即可排查。正常情况下，该重叠率应接近0%。具体到保守单拷贝基因编码区（CDS），如果发现大量高置信度编码基因（尤其是NLR抗病基因、蛋白激酶或保守单拷贝基因）的外显子被转座子注释大面积覆盖，须立即追溯对应的一致性条目并将其从文库中剔除。

第五项是标准基准测试指标（Precision、Recall、F1与FDR）。这类评估需要可靠的参考集。在开发新算法或针对模式植物（如水稻、玉米）优化流程参数时，若存在经专家长期手工精修的黄金标准基因组区段，可按碱基水平计算注释结果的精确率（Precision）、召回率（Recall）、假发现率（FDR）及综合F1得分，用以定量衡量不同注释策略的优劣（doi:10.1186/s13059-019-1905-y）。

### 7.3.3 多单倍型与泛基因组时代的转座子注释挑战

在过去二十年间，植物基因组学主要停留在单物种、单份单倍体参考基因组阶段，例如栽培葡萄长期以高度纯合的近交系PN40024作为唯一参考。随着PacBio HiFi与Hi-C单倍型分型组装技术成熟，植物基因组学进入了多单倍型解析（haplotype-resolved）与泛基因组（pangenome）阶段，一项典型的作物演化研究往往同时包含数十个甚至上百个涵盖栽培品种与野生近缘种的完整单倍型组装。传统单基因组注释流程已不适用。当研究尺度从1个基因组骤增至100个单倍型基因组时，面向单基因组设计的从头注释范式会暴露出四类系统性问题。

首先是家族命名彼此割裂。如果对泛基因组中的100个单倍型分别独立运行EDTA或RepeatModeler，每个单倍型都会生成一套各自独立的随机编号文库。单倍型A中的`TE_00000452`与单倍型B中的`TE_00001893`在生物学上同属一个活跃的*Copia*家族，在注释表中却使用毫无关联的编号。研究者因此无法直接汇总统计某特定转座子家族在这100个单倍型中的拷贝数扩张与收缩轨迹。

其次是启发式算法波动引发的假性存在/缺失（Artificial PAV）与可比性丧失。从头预测和聚类算法高度依赖输入基因组的拷贝数分布与随机种子。假设某个年轻转座子家族在品种A中恰好有5个完整拷贝，达到聚类阈值被收入文库A；而在品种B中仅有2个退化拷贝，未达阈值而被文库B漏掉。随后各自用各自的文库屏蔽基因组，结果表就会显示该家族仅存在于品种A而在品种B中完全缺失。这其实只是计算制造的假象。跨材料比较的科学可比性也随之被破坏。

第三是跨单倍型边界漂移干扰结构变异（SV）与TIPs解析。即便两个单倍型各自独立构建的文库都捕获了同一个转座子家族，由于参与构库的拷贝子集不同，文库A中该家族的一致性序列可能比文库B长出35 bp，或者分类标签一个标为`LTR/Gypsy`、另一个标为`LTR/unknown`。当研究者比对这两个高度杂合的葡萄单倍型以鉴定转座子插入多态性（TIPs）时，人为的边界漂移和标签冲突会导致大量真实等位插入被误判为复杂结构变异。这会直接扭曲下游变异解析。

第四是计算资源与人工精修成本大幅攀升。在单个500 Mb的葡萄单倍型上完整运行一次包含RepeatModeler的EDTA流程，可能需要数十至上百核小时。对上百个单倍型重复执行全套从头聚类会造成大量算力浪费。逐套精修更无从谈起。研究者不可能对上百套彼此独立的文库逐一开展人工精修。

### 7.3.4 泛基因组一致性文库构建与联合注释策略（以panEDTA为例）

多单倍型注释需要统一参考库。为解决多单倍型与泛基因组时代的转座子注释难题，国际学界确立了先汇聚构库、再统一重新注释的原则：跨越所有目标基因组或单倍型，构建一套唯一、非冗余、边界统一且经过严格去污染的泛基因组一致性转座子文库（pan-TE library），随后冻结该文库，用同一参考库对泛基因组中的每一个单倍型执行统一的同源注释与结构整合。这一策略在植物界最具代表性的工程实现即为panEDTA流程[待确认]。

panEDTA工作流分为四个阶段。第一阶段是单基因组或代表性单倍型的独立结构预测，对泛基因组中的每一个单倍型组装（若样本量极大，如超过数十个单倍型且包含大量近缘品种，也可先按系统发育代表性抽取涵盖所有物种和主要演化支的核心单倍型子集）独立运行基于结构的从头预测（LTR_retriever、TIR-Learner、HelitronScanner），分别提取各单倍型的高置信度完整转座子候选集与初步文库[待确认]。

第二阶段是跨基因组冗余合并与泛基因组一致性文库（pan-TElib）构建，将所有单倍型产出的候选一致性序列汇集到总池中，执行三道清洗与整合。第一道做拷贝数与假阳性过滤，剔除在全泛基因组范围内仅出现极少碎片、缺乏多拷贝支持或与宿主蛋白质编码序列（CDS）显著匹配的污染条目，大幅压低跨基因组汇总带来的假阳性累积。第二道按80-80-80规则做泛基因组级去冗余聚类，使用CD-HIT-EST或类似聚类工具对总池序列按统一相似度与覆盖度阈值聚类，使分布在数十个不同物种或品种中的同一转座子家族合并为唯一一条代表性一致性序列，并赋予全局统一的标准化家族编号（如Wicker三字母代码前缀）。第三道开展集中式蛋白域分类与重点精修。全泛基因组最终只需维护这一套文库。研究者可将有限的专家人力集中投入对这套pan-TElib头部家族的半自动/手动精修与宿主NLR基因排查，让全部基因组共享精修结果。

第三阶段是基于统一pan-TElib的全泛基因组联合重注释。此时参考文库已定稿并冻结。流程以pan-TElib作为唯一参考库，并行调用RepeatMasker对泛基因组中的每一个单倍型做全基因组同源屏蔽，再将同源注释结果与各单倍型在第一阶段检出的完整结构注释（`*.intact.gff3`）做坐标整合，生成每个单倍型最终的标准化GFF3注释文件[待确认]。

第四阶段是跨单倍型可比性验证与下游泛基因组整合。由于所有单倍型均使用同一套pan-TElib注释，同一个转座子家族在所有野生种、栽培品种和两个杂合单倍型中都拥有完全一致的家族名称、超家族归属与参考边界。跨材料比较由此具备统一口径。

葡萄属（*Vitis*）泛基因组研究具体展现了这一策略的效用。比较北美野生葡萄、东亚野生葡萄与欧亚栽培葡萄时，统一文库可以准确量化究竟是哪几个特定的*Gypsy*或*Copia*家族在某个地理演化支中发生了谱系特异性爆发，避免因独立构库导致的假性差异。稀有拷贝也能借此被反向检出。对于某些在栽培葡萄中仅存1至2个拷贝、极易在单基因组聚类中漏检的年轻活跃家族，若它在某个野生近缘种中拥有较高拷贝数，pan-TElib就能将其捕获并反向准确标注出栽培葡萄中的稀有拷贝。这套统一注释也为下一章的群体转座子插入多态性（TIPs）鉴定、群体遗传学选择检验及TE-GWAS表型关联分析提供了统一的坐标与家族口径。

## 7.4 植物 LTR 反转录转座子的 Inpactor 系列工具

第7.1–7.3节以 RepeatMasker、RepeatModeler2、LTR_retriever 和 EDTA 为主线。与这条主线并列、但不取代 CDS 门控 trusted 文库的，是 Orozco-Arias 等人发展的 Inpactor 系列。下列说明只依据已打开的论文与软件说明。上文已有表述保持不变。

Inpactor（doi:10.3390/biology7020032；https://github.com/simonorozcoarias/Inpactor）是面向大型植物基因组的并行流程，用于对 LTR 反转录转座子做分类、区分自主与非自主拷贝、构建基于反转录酶的系统发育，并估算插入时间。该文以菠萝基因组为例作了演示。

Inpactor2（doi:10.1093/bib/bbac511；https://github.com/simonorozcoarias/Inpactor2）在组装基因组上结合深度学习与结构特征，检测完整 LTR 反转录转座子、过滤碎片与嵌套插入，并分类到超家族和谱系，输出半整理的 FASTA 文库。训练数据来自 InpactorDB。软件说明亦指出可选地调用 RepeatMasker 做注释。

InpactorDB（doi:10.3390/genes12020190；检索页 https://inpactordb.github.io；论文数据可用性声明为 doi:10.5281/zenodo.4386317）是谱系级植物 LTR 参考集，文中为 195 个基因组、108 个物种，去冗余后 67,241 条完整元件。它同时用于训练全连接与卷积网络。分类粒度为谱系级。

SENMAP（期刊论文 doi:10.1515/jib-2021-0036；会议摘要 doi:10.1109/ci-ibbi54220.2021.9626130；https://github.com/simonorozcoarias/SENMAP）用于植物 LTR 文库整理。它用卷积网络区分完整与非完整拷贝。

同一工作线上还有：植物反转录转座子结构、识别与分类的综述（doi:10.3390/ijms20153837）；机器学习用于转座子检测与分类的系统调查（doi:10.7717/peerj.8311）；基于 k-mer 的植物 LTR 分类方法（doi:10.7717/peerj.11456）；以及这些任务中性能指标的比较（doi:10.3390/pr8060638）。YORO（doi:10.1371/journal.pone.0291925；https://github.com/simonorozcoarias/YORO）把卷积网络用于基因组目标检测。PanTEon（doi:10.64898/2026.04.01.715927；https://github.com/simonorozcoarias/PanTEon）是跨界分类器比较框架的预印本。它不属于默认注释流程。

## 本章参考文献

- doi:10.1038/nrg2165
- doi:10.1073/pnas.1921046117
- doi:10.1093/nar/gkm286
- doi:10.1186/1471-2105-9-18
- doi:10.1104/pp.17.01310
- doi:10.1186/s13059-019-1905-y
- doi:10.1093/nar/gky730

---

## 补充图（开放来源与机制示意）

![OA ch07 berte 2026 fig2 hierarchical benchmark deepte terl tesorter](../figures/external_20261224/OA_ch07_berte_2026_fig2_hierarchical_benchmark_deepte_terl_tesorter.png)

*基准比较。Figure 2 from Chen et al., Brief Bioinform 2026. https://doi.org/10.1093/bib/bbag646. CC BY 4.0.*
来源：Chen Y, Qi Y, Wu Y, Zhang F, Li X, Liao X, Shang X. Brief Bioinform 2026. DOI: https://doi.org/10.1093/bib/bbag646 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC13801336/ (Figure 2。原图注开头：Performance comparison of BERTE and other methods on Dataset 1.)；许可：CC BY 4.0。

![OA ch07 earlgrey 2024 fig2 summary pie kimura landscape](../figures/external_20261224/OA_ch07_earlgrey_2024_fig2_summary_pie_kimura_landscape.png)

*工具输出（占比饼图 + Kimura 重复景观）（Earl Grey, MBE 2024, 10.1093/molbev/msae068, PMC11003543 (Fig. 2)）。*
来源：Earl Grey, MBE 2024, 10.1093/molbev/msae068, PMC11003543 (Fig. 2)；链接：[https://doi.org/10.1093/molbev/msae068](https://doi.org/10.1093/molbev/msae068)；许可：CC BY 4.0。

![OA ch07 earlgrey 2024 fig4 benchmark mcc classification](../figures/external_20261224/OA_ch07_earlgrey_2024_fig4_benchmark_mcc_classification.png)

*基准比较（MCC、正确/错分/漏检）（Earl Grey, MBE 2024, 10.1093/molbev/msae068, PMC11003543 (Fig. 4)）。*
来源：Earl Grey, MBE 2024, 10.1093/molbev/msae068, PMC11003543 (Fig. 4)；链接：[https://doi.org/10.1093/molbev/msae068](https://doi.org/10.1093/molbev/msae068)；许可：CC BY 4.0。

![OA ch07 edta 2019 fig2 benchmark repeatmodeler general annotators](../figures/external_20261224/OA_ch07_edta_2019_fig2_benchmark_repeatmodeler_general_annotators.png)

*基准比较。Fig. 2 from Ou et al., Genome Biol 2019. https://doi.org/10.1186/s13059-019-1905-y. CC BY 4.0.*
来源：Ou S, Su W, Liao Y, Chougule K, Agda JRA, Hellinga AJ, Lugo CSB, Elliott TA, Ware D, Peterson T, Jiang N, Hirsch CN, Hufford MB. Genome Biol 2019. DOI: https://doi.org/10.1186/s13059-019-1905-y ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC6913007/ (Fig. 2。原图注开头：Annotation performance of general repeat annotators compared to the rice curated annotation.)；许可：CC BY 4.0。

![OA ch07 edta 2019 fig6 benchmark misclassification radar](../figures/external_20261224/OA_ch07_edta_2019_fig6_benchmark_misclassification_radar.png)

*基准比较（雷达图）。Fig. 6 from Ou et al., Genome Biol 2019. https://doi.org/10.1186/s13059-019-1905-y. CC BY 4.0.*
来源：Ou S, Su W, Liao Y, Chougule K, Agda JRA, Hellinga AJ, Lugo CSB, Elliott TA, Ware D, Peterson T, Jiang N, Hirsch CN, Hufford MB. Genome Biol 2019. DOI: https://doi.org/10.1186/s13059-019-1905-y ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC6913007/ (Fig. 6。原图注开头：Benchmarking of the EDTA pipeline (misclassification rate).)；许可：CC BY 4.0。

![OA ch07 hite 2024 fig1 workflow](../figures/external_20261224/OA_ch07_hite_2024_fig1_workflow.png)

*流程图（HiTE, Nat Commun 2024, 10.1038/s41467-024-49912-8, PMC11219922 (Fig. 1)）。*
来源：HiTE, Nat Commun 2024, 10.1038/s41467-024-49912-8, PMC11219922 (Fig. 1)；链接：[https://doi.org/10.1038/s41467-024-49912-8](https://doi.org/10.1038/s41467-024-49912-8)；许可：CC BY 4.0。

![OA ch07 hite 2024 fig2 benchmark perfect TE](../figures/external_20261224/OA_ch07_hite_2024_fig2_benchmark_perfect_TE.png)

*基准比较（HiTE, Nat Commun 2024, 10.1038/s41467-024-49912-8, PMC11219922 (Fig. 2)）。*
来源：HiTE, Nat Commun 2024, 10.1038/s41467-024-49912-8, PMC11219922 (Fig. 2)；链接：[https://doi.org/10.1038/s41467-024-49912-8](https://doi.org/10.1038/s41467-024-49912-8)；许可：CC BY 4.0。

![OA ch07 hite 2024 fig5 rice composition terminal motifs](../figures/external_20261224/OA_ch07_hite_2024_fig5_rice_composition_terminal_motifs.png)

*工具输出（组成比例 + 末端序列 logo）（HiTE, Nat Commun 2024, 10.1038/s41467-024-49912-8, PMC11219922 (Fig. 5)）。*
来源：HiTE, Nat Commun 2024, 10.1038/s41467-024-49912-8, PMC11219922 (Fig. 5)；链接：[https://doi.org/10.1038/s41467-024-49912-8](https://doi.org/10.1038/s41467-024-49912-8)；许可：CC BY 4.0。

![OA ch07 inpactor2 2022 fig6 ltr classifier benchmark radar](../figures/external_20261224/OA_ch07_inpactor2_2022_fig6_ltr_classifier_benchmark_radar.png)

*基准比较（雷达图）。Figure 6 from Orozco-Arias et al., Brief Bioinform 2022（2022-12-10 发表；Europe PMC 记为 2023）. https://doi.org/10.1093/bib/bbac511. CC BY 4.0.*
来源：Orozco-Arias S, Humberto Lopez-Murillo L, Candamil-Cortés MS, Arias M, Jaimes PA, Rossi Paschoal A, Tabares-Soto R, Isaza G, Guyot R. Brief Bioinform 2022（2022-12-10 发表；Europe PMC 记为 2023）. DOI: https://doi.org/10.1093/bib/bbac511 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC9851300/ (Figure 6。原图注开头：Benchmarking of LTR-RT classifier tools.)；许可：CC BY 4.0。

![OA ch07 mchelper 2024 fig2 library consensus and family quality](../figures/external_20261224/OA_ch07_mchelper_2024_fig2_library_consensus_and_family_quality.png)

*基准比较（一致性序列数与家族质量）（MCHelper, Genome Res 2024, 10.1101/gr.278821.123, PMC11694758 (Figure 2)）。*
来源：MCHelper, Genome Res 2024, 10.1101/gr.278821.123, PMC11694758 (Figure 2)；链接：[https://doi.org/10.1101/gr.278821.123](https://doi.org/10.1101/gr.278821.123)；许可：CC BY 4.0。

![OA ch07 mchelper 2024 fig6 genome TE order proportions](../figures/external_20261224/OA_ch07_mchelper_2024_fig6_genome_TE_order_proportions.png)

*工具输出（各 TE 目的基因组占比）（MCHelper, Genome Res 2024, 10.1101/gr.278821.123, PMC11694758 (Figure 6)）。*
来源：MCHelper, Genome Res 2024, 10.1101/gr.278821.123, PMC11694758 (Figure 6)；链接：[https://doi.org/10.1101/gr.278821.123](https://doi.org/10.1101/gr.278821.123)；许可：CC BY 4.0。

![OA ch07 panteon 2026 fig5 superfamily f1 heatmap classifiers](../figures/external_20261224/OA_ch07_panteon_2026_fig5_superfamily_f1_heatmap_classifiers.png)

*基准比较（热图）。Figure 5 from Orozco-Arias et al., Nucleic Acids Res 2026. https://doi.org/10.1093/nar/gkag1356. CC BY 4.0.*
来源：Orozco-Arias S, Ferrer-Pomer A, de Goes B, Gaviria-Orrego M, Gómiz-Fernández M, Llatser-Torres A, Paschoal AR, Guyot R, Gabaldón T. Nucleic Acids Res 2026. DOI: https://doi.org/10.1093/nar/gkag1356 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC13862896/ (Figure 5。原图注开头：(A) F1 heatmap (rows = superfamilies sorted by TE order; columns = tools A–Z).)；许可：CC BY 4.0。

![OA ch07 tesorter 2022 fig1 pipeline classifier benchmark trees](../figures/external_20261224/OA_ch07_tesorter_2022_fig1_pipeline_classifier_benchmark_trees.png)

*流程图 + 基准比较 + 系统树。Figure 1 from Zhang et al., Hortic Res 2022. https://doi.org/10.1093/hr/uhac017. CC BY 4.0.*
来源：Zhang RG, Li GY, Wang XL, Dainat J, Wang ZX, Ou S, Ma Y. Hortic Res 2022. DOI: https://doi.org/10.1093/hr/uhac017 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC9002660/ (Figure 1。原图注开头：(a) A flowchart illustrating the TEsorter pipeline. (b) Comparison of performance among six TE classifiers...)；许可：CC BY 4.0。

![OA ch07 tetrimmer 2025 fig4 report plots before after](../figures/external_20261224/OA_ch07_tetrimmer_2025_fig4_report_plots_before_after.png)

*工具输出（精修前后报告图）（TEtrimmer, Nat Commun 2025, 10.1038/s41467-025-63889-y, PMC12462492 (Fig. 4)）。*
来源：TEtrimmer, Nat Commun 2025, 10.1038/s41467-025-63889-y, PMC12462492 (Fig. 4)；链接：[https://doi.org/10.1038/s41467-025-63889-y](https://doi.org/10.1038/s41467-025-63889-y)；许可：CC BY 4.0。

![P ch11 arabidopsis fish nuclei](../figures/external_20261224/P_ch11_arabidopsis_fish_nuclei.png)

*荧光原位杂交（FISH）：拟南芥细胞核经 DAPI 染色，并用 BAC 探针杂交（绿色和洋红色信号）。图片：Gwénaël M. D. J.-M. Gaussand, Qi Jia, Eric van der Graaff, Gerda E. M. Lamers, Paul F. Fransz, Paul J. J. Hooykaas, Sylvia de Pater，CC BY 3.0，来自 Wikimedia Commons。*
来源：[File:Fpls-02-00009-g003.png](https://commons.wikimedia.org/wiki/File:Fpls-02-00009-g003.png)；许可：CC BY 3.0。

