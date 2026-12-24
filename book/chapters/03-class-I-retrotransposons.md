# 第3章 Ⅰ类转座子（反转录转座子）的结构与生活史

## 3.1 LTR反转录转座子的结构与反转录机制

### 3.1.1 完整LTR反转录转座子的模块结构

长末端重复序列反转录转座子（long terminal repeat retrotransposons，简称LTR反转录转座子）是真核生物（尤其是高等植物）基因组中丰度最高、对基因组大小演化影响最大的一类转座子。一条完整的自主型LTR反转录转座子全长通常在4 kb至15 kb之间，个别大型植物家族可超过20 kb。不同超家族与物种间的序列分歧很大。尽管如此，几乎所有自主型LTR反转录转座子都遵循保守的模块化架构：两端由一对方向完全相同的长末端重复序列（5'-LTR和3'-LTR）夹带中央的内部编码区，两侧紧邻插入时在宿主基因组上产生的4至6 bp（最常见为5 bp）靶位点重复（TSD）（doi:10.1038/nrg2165）。

长末端重复序列（LTR）的长度通常为数百bp至数kb，极少数植物家族可达5 kb以上。由于反转录机制的特点，刚刚完成插入的年轻LTR转座子，其5'-LTR与3'-LTR的核苷酸序列百分之百一致。每侧LTR包含三个连续功能亚区。U3（3'端特有区）携带宿主RNA聚合酶Ⅱ识别的启动子核心元件（如TATA框、CAAT框）以及响应环境胁迫或发育信号的顺式调控增强子；R（重复区）位于U3与U5之间，其5'边界为转录起始位点（TSS），3'边界含多聚腺苷酸化（poly(A)）加尾信号；U5（5'端特有区）位于转录起始位点下游，参与维持RNA二级结构与反转录起始。绝大多数经典LTR的两端还带有保守的短反向二核苷酸，5'端以`5'-TG...`起始，3'端以`...CA-3'`终止，既是整合酶特异性识别和切割双链cDNA的位点，也是LTR_FINDER、LTR_retriever等生物信息学结构预测工具界定LTR精确边界的主要判据。

内部区域两侧各有一段非编码顺式元件。位于内部区域5'端、紧邻5'-LTR下游的是引物结合位点（primer binding site，PBS），长约12至18 bp，可与宿主细胞内某种特定转移RNA（tRNA，最常见为起始甲硫氨酸tRNA，即$\text{tRNA}^{\text{Met}}$）的3'端接受臂高度互补配对，在反转录启动阶段锚定tRNA作为负链DNA合成引物。位于内部区域3'端、紧邻3'-LTR上游的是多聚嘌呤区（polypurine tract，PPT），长约10至20 bp，几乎完全由腺嘌呤（A）和鸟嘌呤（G）组成，可在反转录过程中抵抗核糖核酸酶H（RNase H）的降解，从而充当正链DNA合成的天然RNA引物。

PBS与PPT之间的中央区域是内部编码区，通常包含*gag*和*pol*两个核心开放阅读框。部分元件将*gag*与*pol*融合为单一的连续长开放阅读框，更多情况下二者彼此独立，依赖阅读框移位（通常为-1移码）或终止密码子通读机制完成翻译。这种调控具有明确的化学计量学意义。病毒样颗粒的组装需要大量Gag结构蛋白，催化反转录与整合的Pol酶类仅需极少量；借助低频率的核糖体移码或通读，转座子得以将Gag与Pol蛋白的表达比例维持在约10:1至20:1之间[待确认]。

*gag*基因编码结构蛋白（Gag）。该蛋白主要包含衣壳蛋白（capsid，CA）和核衣壳蛋白（nucleocapsid，NC）两个结构域：衣壳蛋白负责在细胞质中自组装，形成包裹转座子RNA的病毒样颗粒（virus-like particle，VLP）；核衣壳蛋白通常含有特征性的`CCHC`锌指基序，具备较强的核酸伴侣活性，可结合单链RNA并促进反转录期间的链转移退火。

*pol*基因编码一条多聚蛋白前体。经自身蛋白酶切割后，该前体释放出四种核心催化酶。其中，天冬氨酸蛋白酶（protease，PR）负责将Gag和Pol多聚蛋白前体准确切割为具有独立功能的成熟蛋白亚基。逆转录酶（reverse transcriptase，RT）先以转座子单链RNA为模板合成负链DNA，再以负链DNA为模板合成双链cDNA。核糖核酸酶H（RNase H，RH）特异性降解RNA-DNA杂合双链中的RNA链，在为正链DNA合成清除模板障碍的同时完整保留PPT引物。属于DDE催化家族的整合酶（integrase，INT）则识别双链cDNA两端的`TG...CA`末端，切除末端多余的2 bp核苷酸（3'端加工），并在宿主染色体上制造交错双链切口，完成cDNA的共价整合。

### 3.1.2 Ty1/Copia与Ty3/Gypsy超家族的结构域排列与演化分化

高等植物基因组中的LTR反转录转座子主要由两大超家族构成，即*Ty1/Copia*（Wicker代码`RLC`，国际病毒分类委员会称为*Pseudoviridae*）和*Ty3/Gypsy*（Wicker代码`RLG`，又称*Metaviridae*）。二者在整体结构（两端LTR、PBS、PPT、*gag*和*pol*）与反转录生化机制上高度相似。真正的分化体现在*pol*基因内部。四个催化结构域的线性排列顺序构成了两大超家族之间清晰的演化界线（doi:10.1038/nrg2165）。

在*Ty1/Copia*超家族中，*pol*基因从5'端到3'端的结构域排列顺序恒定为**PR — INT — RT — RH**，整合酶（INT）位于逆转录酶（RT）上游。*Ty3/Gypsy*超家族的排列顺序则恒定为**PR — RT — RH — INT**，整合酶（INT）位于逆转录酶（RT）和RNase H（RH）下游（doi:10.1038/nrg2165）。逆转录病毒同样采用后一种顺序。脊椎动物逆转录病毒（如HIV）与内源性逆转录病毒（ERV）的*pol*区结构域排列均为PR—RT—RH—INT，系统发育分析也证实*Ty3/Gypsy*与逆转录病毒的亲缘关系远较*Ty1/Copia*密切。

除核心结构域排列顺序的差异外，这两大超家族在植物基因组中各自演化出多个亚谱系（lineages），并在染色体分布偏好与蛋白附加结构域上明显分化。植物*Ty3/Gypsy*内部存在两大主要分支，即*Chromovirus*（色质病毒样分支，包含*Tekay*、*CRM*、*Reina*、*Galadriel*等亚谱系）与非*Chromovirus*分支（包含*Athila*、*Tat*/*Ogre*等亚谱系）[待确认]。*Chromovirus*分支的整合酶（INT）C端常携带一个额外的色质结构域（chromodomain），能够特异性识别宿主染色质上富含H3K9me2/3等异染色质组蛋白修饰的区域，将*Gypsy*元件的整合靶向引导至基因稀少、重组率极低的着丝粒与近着丝粒异染色质区。着丝粒特异的*CRM*（centromeric retrotransposon）亚谱系甚至可直接靶向富含CENH3组蛋白的功能着丝粒核心区。这种靶向策略大幅降低了插入致死风险。避开宿主必需基因后，*Gypsy*元件得以在植物基因组中安全积累至极高的拷贝数。

相比之下，*Ty1/Copia*超家族（植物中常见*Ale*、*Angela*、*Bianca*、*Ivana*、*SIRE*、*TAR*、*Tork*等亚谱系）总体上缺乏负责异染色质靶向的色质结构域，在染色体上的分布更为分散，在基因丰富的常染色质臂上出现频率显著高于*Gypsy*。部分植物*Copia*（如*SIRE*亚谱系，即Sireviruses）和*Gypsy*（如*Athila*亚谱系）还在*pol*基因下游演化出一个类似逆转录病毒包膜蛋白的开放阅读框（*env*-like ORF）。这类元件能否跨细胞感染尚无定论。受植物细胞外层坚硬细胞壁的阻隔，这些*env*样蛋白是否具备跨细胞感染能力至今缺乏确凿证据，目前普遍认为它们可能仅参与胞内转运，或已退化为无功能残迹[待确认]。

### 3.1.3 “复制-粘贴”生活史：从转录、胞质反转录到基因组整合

LTR元件采用“复制-粘贴”方式扩增。其完整生活史跨越细胞核与细胞质两个空间区室，涵盖转录、胞质反转录与基因组整合等连续环节。

生活史始于细胞核内的转录。解除表观遗传沉默（例如遭遇高温、干旱、病原菌侵染或组织培养等胁迫）后，宿主RNA聚合酶Ⅱ（Pol II）结合至5'-LTR的U3启动子区，从5'-LTR内部U3与R的交界处启动转录，依次通读5'-LTR的R和U5区、PBS、*gag*、*pol*与PPT，最终在3'-LTR内部R与U5的交界处识别多聚腺苷酸化信号并终止转录，加上5'端帽子结构和3'端poly(A)尾。此时生成的全长转座子mRNA并不包含完整的两端LTR：5'端缺失U3区，结构为`R-U5-...`；3'端缺失U5区，结构为`...-U3-R`。如何在后续反转录中以这条两端残缺的RNA为模板，重新合成两端均含完整`U3-R-U5`的双链DNA，需要依靠接下来的两次链转移完成。

转座子RNA出核后承担双重角色。一部分作为mRNA在宿主核糖体上翻译生成Gag结构蛋白和Gag-Pol融合蛋白；另一部分作为基因组RNA模板（通常由两条RNA分子构成二聚体），被Gag蛋白特异性识别并包裹，在细胞质中自组装成封闭的病毒样颗粒（VLP）。VLP既能将转座子RNA与细胞质中的核酸降解酶隔离开来，又把逆转录酶、RNase H、整合酶及捕获的宿主特定tRNA高度浓缩在狭小反应腔内，显著提高了后续反转录的效率。

负链反转录在VLP内部启动。宿主tRNA的3'端与转座子RNA上的PBS互补退火，其游离的3'-OH充当引物。逆转录酶（RT）以转座子RNA为模板，沿5'方向依次拷贝5'-U5和5'-R区，抵达RNA模板最5'末端时停止，生成一段较短的“负链强停DNA”（minus-strand strong-stop DNA）。紧接着，RNase H降解与这段负链DNA配对的RNA模板（即5'端的R和U5区），使负链DNA上的R区单链暴露。由于转座子RNA的3'端同样含有一个完全相同的R区，暴露出的负链DNA在核衣壳蛋白协助下发生第一次链转移（first strand transfer），从RNA的5'端跳转并退火结合到3'端R区上。随后，逆转录酶继续以RNA为模板沿内部区域向5'方向延伸，合成覆盖`U3-PPT-pol-gag-PBS`的完整负链cDNA。

负链cDNA合成期间，RNase H同步降解杂合双链中的大部分RNA模板，唯独保留耐受其切割的PPT寡核苷酸片段。PPT随即充当天然RNA引物。它引导逆转录酶以负链cDNA为模板向3'方向合成正链DNA，依次拷贝3'-LTR的`U3-R-U5`以及位于负链最末端（原本由tRNA模板拷贝而来）的PBS互补序列，形成“正链强停DNA”。随后，RNase H切掉tRNA引物，暴露出正链强停DNA末端的PBS序列，使其与负链cDNA另一端的PBS互补配对，发生第二次链转移（second strand transfer）。链转移完成后，正链和负链互为模板向两端双向延伸补齐。经过这两次链转移，RNA中原本残缺的U3和U5区在两端均被复制补全，最终生成一条两端完全相同、结构完整的`U3-R-U5`双链cDNA分子。

合成完毕的双链cDNA与整合酶（INT）等蛋白结合形成整合前复合物（pre-integration complex，PIC），通过核孔主动转运，或借细胞有丝分裂核膜解体之机进入细胞核。整合酶识别双链cDNA两端的`TG...CA`保守末端，先从每条链的3'端切除2个核苷酸（3'端加工），暴露出活性的`CA-3'-OH`。随后，整合酶在宿主染色体靶位点上制造相距4至6 bp（典型为5 bp）的交错双链切口，催化链转移反应将cDNA两端共价连接到宿主DNA切口上。最后，宿主细胞的DNA损伤修复系统填补两侧单链缺口并封闭连接，在插入位点两侧留下5 bp TSD。新插入拷贝的两端LTR序列100%一致。原位点的母本拷贝则保持完整。

### 3.1.4 单LTR（solo-LTR）的形成与非自主衍生物（LARD、TRIM）

若LTR反转录转座子只增不减，植物基因组将在较短的演化时间内持续膨胀。基因组内存在与之抗衡的清除机制。这一机制直接依托于LTR本身的结构特征，最终形成单LTR（solo-LTR）。

完整LTR反转录转座子的两端带有长度数百bp至数kb、序列高度一致的同向重复序列（5'-LTR与3'-LTR），在DNA复制或减数分裂重组过程中极易发生元件内不等同源重组（intra-element unequal homologous recombination）。当同一条染色体上的5'-LTR与3'-LTR发生错配联会并完成同源交换时，位于两个LTR之间的整个内部编码区（*gag*、*pol*、PBS、PPT）会连同一个杂合LTR被环化切除。环状DNA将在细胞分裂中迅速丢失。留在染色体原位上的，仅是由原始5'-LTR前半段与3'-LTR后半段拼接而成的单一LTR序列，即solo-LTR。

区分solo-LTR与普通LTR断裂残片，可直接核查两侧的TSD。solo-LTR产生于保留原始元件最外侧边界的同源重组，两端依然完好保留着原始完整元件插入时留下的那一对相同的4至6 bp TSD。在水稻、拟南芥和葡萄等许多植物基因组中，solo-LTR的拷贝数常远超完整LTR拷贝数。这一比例反映基因组的重组清除能力。比较基因组学中常使用“solo-LTR与完整LTR的比值（solo:intact ratio）”来定量衡量一个物种清除冗余DNA、对抗基因组膨胀的重组效率。一般而言，LTR长度越长、重组率越高的常染色质区越易发生同源重组并积累高比例的solo-LTR；在重组受抑制的着丝粒异染色质区，完整拷贝和嵌套拷贝则更容易被长期保留。

LTR元件还分化出两类非自主元件。与通过同源重组彻底清除内部区域的solo-LTR不同，这两类元件结构完整，却完全丧失了编码能力，分别是LARD（large retrotransposon derivatives，大型反转录转座子衍生物）与TRIM（terminal-repeat retrotransposons in miniature，末端重复反转录转座子微型元件）[待确认]。

LARD最初在大麦等禾本科植物中被系统描述，全长通常在4 kb以上，两端拥有长达数kb的完整同向LTR、保守的PBS和PPT以及清晰的5 bp TSD，但其内部区域不含任何可识别的*gag*或*pol*开放阅读框，取而代之的是一段长数kb、富含二级结构的非编码序列[待确认]。TRIM的体型则小得多。这类高度精简的非自主LTR元件最早由Witte等人在马铃薯、拟南芥等双子叶植物中鉴定[待确认]，全长通常仅300 bp至1000 bp，两端LTR多在100至250 bp之间，中间仅隔着约100至300 bp的内部非编码区，但依然完整保留了`TG...CA`末端、PBS、PPT及5 bp TSD。

两类元件均不编码任何蛋白质。不过，LARD和TRIM保留了转录、包装进VLP、反转录和整合所需的全部顺式作用信号。只要宿主基因组中存在共享同源LTR或VLP包装信号的活跃自主型LTR反转录转座子，LARD和TRIM就能反式劫持其Gag、RT和INT蛋白复合体完成“复制-粘贴”扩增。由于TRIM体型极小、对宿主基因破坏力低，它们在葡萄、水稻和十字花科等多种植物的基因邻近区域和内含子中广泛分布，常作为顺式调控元件的潜在供体参与基因表达演化。

## 3.2 非LTR反转录转座子：LINE与SINE

### 3.2.1 LINE元件的结构特征与5'端截短现象

与两端带有长末端重复序列、在细胞质VLP中完成反转录的LTR元件不同，非LTR反转录转座子（non-LTR retrotransposons）采用不同的结构设计与原位整合策略。该类元件主要由两大目构成。其中，自主型成员为长散在核元件（LINE，long interspersed nuclear elements），非自主型成员为短散在核元件（SINE，short interspersed nuclear elements）（doi:10.1038/nrg2165）。

一条结构完整的自主型LINE元件全长通常在4 kb至7 kb之间，两端没有任何长末端重复序列（既无LTR也无TIR）。从5'端至3'端，其结构依次为5'非翻译区（5' UTR）、两个开放阅读框（ORF1和ORF2）、3'非翻译区（3' UTR）以及3'端poly(A)尾（部分演化分支为简单串联重复尾）。5' UTR的结构安排较为特殊。其内部包含一个由宿主RNA聚合酶Ⅱ识别的元件内启动子（in-element promoter），转录起始位点位于元件的最5'端边界，使转录出的mRNA携带完整的5' UTR信息，从而保证子代拷贝整合到新位点后依然自带启动子并保持转录活性。

ORF1编码一种RNA结合蛋白。该蛋白（ORF1p）通常含有卷曲螺旋（coiled-coil）结构域和核酸伴侣活性，能以三聚体形式大量结合LINE的mRNA并组装成核糖核蛋白复合物（RNP），保护RNA免受降解，同时协助其在细胞核内与靶DNA退火。ORF2编码多功能大型酶蛋白（ORF2p），集中了LINE转座所需的两个催化结构域：核酸内切酶（endonuclease，EN）与逆转录酶（reverse transcriptase，RT）。依据核酸内切酶的演化起源，真核生物LINE可分为两大演化谱系：较古老的分支（如*R2*类元件）在C端编码限制性内切酶样（REL）结构域，常具高度位点特异性（如特异性插入核糖体RNA基因内部）；在植物和哺乳动物中占主导地位的现代分支（如哺乳动物的L1以及植物中的L1、*RTE*类元件）则在N端编码无嘌呤/无嘧啶内切酶样（APE-like）结构域，识别基因组中广泛分布的富含AT的松散靶位点（例如人类L1偏好`5'-TTTT/AA-3'`）[待确认]。

LINE元件在真核生物基因组中留下的典型特征是高频的5'端截短（5' truncation）。在绝大多数植物和动物基因组中，高达90%以上的LINE拷贝都不完整：它们完好保留了3'端poly(A)尾和3' UTR，但5'端发生了不同程度的随机缺失，缺失长度从几百bp到几乎覆盖整个ORF2和ORF1不等。这种普遍的5'端截短直接源于LINE从3'端向5'端进行的原位反转录过程。逆转录酶合成cDNA时进程性（processivity）有限，易在中途从RNA模板解离脱落，或被宿主细胞内的DNA修复酶提前截断，导致反转录在抵达RNA 5'端之前便告终止。由于缺失了5' UTR的内部启动子和核心编码区，绝大多数新产生的5'截短LINE拷贝自诞生起就丧失了再次转座的能力，成为基因组中静默的“死拷贝”（dead-on-arrival）。TSD的长度同样缺乏固定约束。不同于LTR元件常见的5 bp，LINE插入两侧的靶位点重复（TSD）长度多在7至20 bp之间波动，有时还会伴随靶位点小片段缺失。

### 3.2.2 靶标引物反转录（TPRT）机制

LINE将反转录与整合偶联于同一位点完成，该机制称为靶标引物反转录（target-primed reverse transcription，简称TPRT）。这一机制最初来自家蚕研究。Luan等人于1993年在研究家蚕*R2*元件时通过体外生化实验首次阐明TPRT[待确认]，随后被证实为所有非LTR反转录转座子（包括LINE和SINE）共有的扩增途径。

两类元件的反转录场所完全不同。LTR反转录转座子先在细胞质VLP中合成完整双链cDNA，再运入细胞核由整合酶插入；LINE的反转录与基因组整合则在细胞核内的染色体靶位点上同步原位完成，具体分为四个步骤：

1. 宿主Pol II从LINE的5' UTR内部启动子启动转录，产生全长带poly(A)尾的mRNA。mRNA随后出核翻译。新生成的ORF1p和ORF2p在核糖体附近表现出强烈的顺式偏好（*cis*-preference），优先结合编码自身的那一条LINE mRNA，共同组装成核糖核蛋白颗粒（RNP），避免酶蛋白被基因组中大量退化的无功能LINE RNA稀释，从而维持自主型LINE的扩增效率。
2. RNP复合体进入细胞核并搜寻靶位点。ORF2p的核酸内切酶（EN）结构域在宿主靶DNA双链的底链上切开一个单链缺口，暴露出游离的`3'-OH`末端；在APE型LINE中，该切口通常位于富含胸腺嘧啶`TTTT`序列的3'端。
3. LINE mRNA的3'端poly(A)尾与靶DNA切口处暴露出的富含T单链区段发生碱基互补配对（退火）。紧接着，ORF2p的逆转录酶（RT）直接利用宿主染色体断裂处的游离`3'-OH`作为引物，以LINE mRNA为模板在染色体切口处原位启动负链cDNA合成。宿主DNA自身即充当引物。它无需像LTR元件那样借用宿主tRNA，这正是“靶标引物反转录”名称的由来。
4. 随着负链cDNA沿mRNA模板向5'方向延伸，宿主DNA的顶链在距离底链切口下游约7至20 bp处发生第二链切割，该切割可由ORF2p或宿主修复核酸酶介导。随后，mRNA模板被降解或置换，负链cDNA的3'端通过微同源配对（microhomology）与顶链切口退火，启动正链cDNA合成。宿主DNA聚合酶与连接酶修补两侧缺口。由于底链切口与顶链切口之间存在7至20 bp的交错距离，修复填补后便在新整合的LINE拷贝两侧生成长度可变的TSD。

这一机制直接解释了LINE的两大特征。第一，第二链切口位置缺乏经典DDE整合酶那样刚性的空间几何约束，导致非LTR元件的TSD长度高度可变；第二，如果逆转录酶在合成负链cDNA中途脱落，或顶链提前借微同源配对截断反转录进程，便会直接产生5'端截短的插入拷贝。

### 3.2.3 SINE元件的起源与对LINE的反式寄生关系

短散在核元件（SINE）全长仅约80至500 bp，属于完全不编码任何蛋白质的非自主型非LTR反转录转座子（doi:10.1038/nrg2165）。尽管体型微小且自身不具备酶学活性，它们在灵长类动物等真核生物基因组中却拥有最庞大的拷贝数规模。SINE是一类高效的分子寄生者。

SINE的演化起源独立于LINE。与源自自主型元件内部缺失的*Ds*、MITEs或TRIM不同，它们几乎全部起源于宿主细胞内由RNA聚合酶Ⅲ（Pol III）转录的小型功能性非编码RNA基因的反转录拷贝。按5'端头部序列的同源来源，真核生物SINE主要分为三类：tRNA衍生型SINE最为古老和普遍，广泛分布于植物、无脊椎动物和绝大多数脊椎动物中，绝大多数植物SINE均属此类；7SL RNA衍生型SINE起源于信号识别颗粒中的7SL RNA，著名代表为人类和灵长类基因组中拷贝数超过百万的*Alu*元件以及啮齿类中的*B1*元件[待确认]；5S rRNA衍生型SINE则起源于核糖体5S rRNA，常见于部分鱼类、软体动物和少数植物中。

典型SINE在结构上呈三段式嵌合组成。5'端头部保留了原始tRNA、7SL RNA或5S rRNA的同源序列，内部包含完整的Pol III内部启动子（如tRNA衍生型SINE中高度保守的A框和B框，相距约30至40 bp），确保SINE自身可在宿主核内高效转录。中间主体区（body）起源不明或源自不同SINE家族间的重组片段，有时带有保守的中央核心结构域。3'端尾部通常是一段poly(A)尾、富含A的简单重复序列，或一段与特定伴侣LINE的3' UTR高度同源的序列。

SINE自身不编码核酸内切酶和逆转录酶，必须依赖同一细胞核内活跃的伴侣LINE提供的ORF2p（有时亦需ORF1p），反式劫持TPRT机制完成扩增。这种反式寄生关系分为两种模式。在严格识别型（stringent recognition）中，许多植物、鱼类和昆虫的特定LINE要求其ORF2p特异性识别自身3' UTR末端的保守茎环结构才能启动反转录；相应的，寄生于这类LINE的SINE（如植物中许多*RTE*伴侣型SINE）必须在3'端演化出与该伴侣LINE 3' UTR高度同源的序列，方可劫持其反转录酶。在宽松识别型（relaxed recognition）中，哺乳动物L1和部分植物L1类LINE的ORF2p对3'端序列要求较为宽松，只要RNA分子具有poly(A)尾即可被识别并启动TPRT；人类*Alu*元件正是借由自身携带的poly(A)尾，高效地反式调用L1的ORF2p完成大规模扩增。

SINE的存续与伴侣LINE紧密绑定。尽管自主型LINE具有强烈的顺式偏好，但SINE凭借Pol III启动子的高转录活性、较短的序列长度（逆转录酶极易一次性合成全长而不发生截短）以及对宿主基因较低的破坏代价，在基因组内的扩增效率往往远超其伴侣LINE本身。

### 3.2.4 植物与动物中LINE/SINE的丰度差异与局部功能影响

动植物中非LTR元件的丰度反差很大。在人类和小鼠等哺乳动物基因组中，非LTR反转录转座子（尤其是L1和*Alu*/*B1*）占据了全基因组30%以上的碱基总量，主导着哺乳动物基因组的结构与演化。但在几乎所有已测序的高等植物（包括拟南芥、水稻、玉米、小麦和葡萄）基因组中，LINE和SINE的总体丰度普遍偏低，二者合计通常仅占植物全基因组的1%至5%左右[待确认]。

这一差异由多重演化力量共同造成。首先，植物基因组中LTR反转录转座子（尤其是*Gypsy*和*Copia*）扩增迅猛，在基因组生态位中占据明显优势；同时，植物具有很高的不等同源重组与非法重组清除速率，基因组DNA的半衰期远短于哺乳动物，缺乏长期爆发能力的古老LINE拷贝很快便被清除。其次，植物演化出严密且多层次的RNA导向DNA甲基化（RdDM）与异染色质沉默体系（详见第5章），能针对高拷贝转座子迅速产生24-nt siRNA并建立可跨代遗传的稳定甲基化沉默，极大压缩了LINE元件的活跃窗口。相比之下，哺乳动物在胚胎发育和生殖细胞形成过程中会经历全基因组范围的DNA甲基化擦除与重编程，这为L1和*Alu*等非LTR元件在生殖系中反复逃逸沉默并实现爆发提供了周期性的机会窗口。

占比偏低并不意味着缺乏功能影响。尽管LINE和SINE在植物全基因组碱基总量中占比很小，但在局部基因区、表观遗传变异与作物重要农艺性状形成中仍多次发挥关键作用。与高度富集于着丝粒异染色质区的*Gypsy*元件不同，植物中的SINE和许多年轻LINE拷贝经常插入基因丰富的常染色质臂、基因内含子以及启动子侧翼区域。

油棕（*Elaeis guineensis*）提供了一个典型案例。通过组织培养大规模微繁油棕时，常出现一种名为“套果”（mantled）的严重体细胞克隆变异，导致花器官同源异型转化、果实败育和产量暴跌。全基因组甲基化与遗传学研究定位到了油棕花器官发育关键MADS-box基因*DEFICIENS*（*EgDEF1*），其内含子中插入了一个名为*Karma*的LINE反转录转座子（doi:10.1038/nature15365）。表型分化取决于该元件的甲基化。正常植株中，*Karma*处于高度DNA甲基化沉默状态（称为“Good Karma”表观等位基因），*EgDEF1*正常剪接表达；而在组织培养胁迫下，*Karma*发生去甲基化（称为“Bad Karma”表观等位基因），导致*EgDEF1*转录本在*Karma*内部产生异常可变剪接与提前终止，最终引发套果表型（doi:10.1038/nature15365）。类似地，在葡萄、马铃薯、玉米和拟南芥中，也已报道多例SINE或LINE插入改变邻近基因甲基化边界、调控胁迫响应转录，或成为分子标记用于品种与克隆系鉴定的实例。

## 3.3 DIRS、PLE及其他特殊反转录元件

### 3.3.1 DIRS元件：酪氨酸重组酶与环状DNA中间体机制

多数教科书和植物基因组学文献常将Ⅰ类反转录转座子简化为LTR与非LTR（LINE/SINE）两大类。但这一划分并不完整。随着跨界基因组测序向原生生物、真菌、无脊椎动物及低等植物延伸，研究者陆续发现了若干结构特殊的反转录元件。在Wicker统一分类体系中，DIRS（*Dictyostelium* intermediate repeat sequence，盘基网柄菌中间重复序列，三字母代码`RYD`）与PLE（*Penelope*-like elements，佩内洛普样元件，三字母代码`RPP`）被确立为与LTR、LINE、SINE平级的两个独立目（doi:10.1038/nrg2165）。剖析这两类元件的分子机制，有助于完整呈现Ⅰ类转座子的演化格局，也能更清楚地理解转座子在演化中组合催化模块的方式。

DIRS最早发现于20世纪80年代。研究者在黏菌盘基网柄菌（*Dictyostelium discoideum*）中鉴定出该元件，最初命名为DIRS-1[待确认]。随后的基因组挖掘证实，DIRS目下至少包含*DIRS*、*Ngaro*和*VIPER*三个超家族，广泛分布于真核生物的多个主要演化支中（doi:10.1038/nrg2165）。

从整体结构看，DIRS元件全长通常在4 kb至6 kb之间，其末端重复结构与经典LTR反转录转座子截然不同。典型DIRS元件的两端为末端反向重复序列（inverted terminal repeats，ITRs），有别于同向重复的LTR；在*Ngaro*超家族中，两端则表现为分裂正向重复序列（split direct repeats，SDRs，即`A1-...-B1-A2-...-B2`的交替排列）。元件内部还保有一段互补序列。该区段称为元件内互补区（in-element complementary region，ICR），可与两端ITR互补配对。

DIRS最突出的分子特征在于其内部编码区。与经典LTR元件一样，DIRS编码一个类似*gag*的结构蛋白以及包含逆转录酶（RT）和核糖核酸酶H（RH）的*pol*区（部分DIRS还携带一个甲基转移酶样结构域MT）。但它的整合酶完全不同。DIRS既不编码经典LTR元件所依赖的DDE型整合酶（INT），也不编码LINE元件的核酸内切酶（EN），其整合功能改由酪氨酸重组酶（tyrosine recombinase，YR）承担（doi:10.1038/nrg2165）。酪氨酸重组酶是一类古老的位点特异性重组酶，常见于原核生物噬菌体（如大肠杆菌$\lambda$噬菌体整合酶）和细菌质粒中；它利用活性中心的保守酪氨酸残基对DNA骨架发起亲核攻击，通过形成共价蛋白-DNA中间体和霍利迪交叉（Holliday junction）完成DNA链的交换与整合。

这一酶系改变了DIRS的整合方式。转录阶段仍由宿主RNA聚合酶Ⅱ产生全长DIRS RNA，随后在逆转录酶和RNase H催化下合成双链cDNA。借助两端ITR（或SDR）与内部互补区（ICR）的序列配对，DIRS在反转录过程中通过特殊的链转移步骤，直接合成一个游离的闭环双链DNA中间体（circular dsDNA intermediate），不同于LTR元件形成带有游离末端的线性双链cDNA。最后，DIRS编码的酪氨酸重组酶识别环状DNA中间体上的特定重组位点及宿主染色体靶位点，催化二者发生保守的位点特异性重组，将整个环状DNA线性化并无缝嵌入宿主基因组。

DIRS元件整合至宿主基因组时完全不产生靶位点重复（TSD）（doi:10.1038/nrg2165）。这一过程不产生交错切口。由于酪氨酸重组酶催化的是精确链交换，不同于DDE整合酶或核酸内切酶制造的交错双链切口，插入位点两侧不会出现任何宿主序列的重复拷贝。由此，DIRS同时偏离了两项常见经验判断：反转录转座子未必带有TSD，末端反向重复序列也不仅见于Ⅱ类DNA转座子。

### 3.3.2 Penelope样元件（PLE）：结构特征与TPRT变体

Penelope样元件（PLE）最初是在研究果蝇（*Drosophila virilis*）杂种劣育（hybrid dysgenesis）现象时被意外发现的[待确认]。杂种劣育早期归因于DNA转座子。该现象指特定品系杂交后代中出现性腺萎缩、高突变率和染色体断裂等综合征，原本以为仅由Ⅱ类DNA转座子（如*D. melanogaster*中的*P*元件）引发，但在*D. virilis*中克隆出的致病元件*Penelope*却被证实是一种结构特殊的反转录转座子[待确认]。

PLE在结构上呈现复合特征，长期难以归入LTR或非LTR中的任何一类。一条典型的自主型PLE全长约3 kb至4 kb，两端常带有假长末端重复序列（pseudo-LTRs，简称pLTRs）。与经典LTR严格同向且长度一致不同，PLE两端的pLTRs既可以同向排列，也可以反向排列，在部分拷贝中甚至完全缺失或仅保留一端，因此得名“假LTR”。此外，许多PLE拷贝在内部编码区保留了剪接体识别的内含子（introns）。这在反转录转座子中极为罕见。由于经过RNA剪接中间体的反转录过程通常会把内含子彻底剔除，PLE中内含子的留存表明其部分RNA模板在尚未完成剪接前即已被反转录并整合回基因组。

编码区方面，典型自主型PLE仅含单一开放阅读框，编码一种融合了逆转录酶（RT）与GIY-YIG型核酸内切酶（EN）的多功能蛋白（doi:10.1038/nrg2165）。系统发育分析显示其演化地位十分古老。PLE的逆转录酶结构域与经典LTR元件或LINE元件的RT亲缘关系都较远，反而与所有真核生物维持染色体末端长度所必需的端粒酶逆转录酶（telomerase reverse transcriptase，TERT）聚为最近的姐妹支[待确认]。其C端的核酸内切酶属于以保守氨基酸基序命名的GIY-YIG超家族，与LINE元件使用的APE型或REL型核酸内切酶毫无同源关系，却与原核生物和真核细胞器中的归巢内含子（homing endonucleases）以及细菌DNA修复酶UvrC同源。

转座机制上，PLE不在胞质VLP中合成线性cDNA，转而采用靶标引物反转录（TPRT）的变体机制。PLE编码的GIY-YIG核酸内切酶在宿主靶DNA上制造交错切口，利用宿主DNA的游离3'-OH作为引物，以PLE RNA为模板原位反转录合成cDNA。其整合特征也与LINE接近。PLE在基因组中同样频繁发生5'端截短，并在插入位点两侧产生长度可变的TSD，通常在6至12 bp之间（doi:10.1038/nrg2165）。至于两端的pLTRs，目前普遍认为其形成与经典LTR的双链转移机制无关，很可能是连续串联转录或串联整合过程中偶然产生的副产物。

PLE目还包含端粒相关亚群。以*Athena*元件为例，这类端粒相关PLE完全丧失了GIY-YIG核酸内切酶结构域，无法在染色体内部随机切割靶位点；相反，它们直接利用染色体端粒天然暴露的游离3'-OH末端作为引物，通过类似端粒酶的方式将自身反转录拷贝直接添加到染色体末端，在蛭形轮虫、部分真菌及少数低等真核生物的端粒维持中发挥着类似于端粒酶的生物学功能[待确认]。这一发现支持了“真核生物端粒酶起源于古老反转录转座子驯化”的假说。

### 3.3.3 特殊反转录元件在植物中的分布稀缺性与演化起源

在绝大多数已测序的被子植物基因组中，DIRS和PLE极度稀缺，甚至完全缺失。拟南芥、水稻、玉米、小麦以及本书范例物种葡萄属（*Vitis*，包括栽培葡萄）等主流被子植物参考基因组里，常规基因组注释几乎检不出任何完整的DIRS或PLE拷贝。绿色植物基部类群的情况有所不同。在绿藻、苔藓、石松类、蕨类以及部分裸子植物中，研究者零星鉴定出了结构可辨的DIRS（尤其是*Ngaro*类）和PLE元件[待确认]，使这类元件在真核生物生命之树上呈现出广泛而零散的斑块状分布（patchy distribution）。

主流假说认为，DIRS和PLE属于真核生物演化极早期的古老祖先谱系，很可能在最后真核生物共同祖先（LECA）时期就已存在。它们与LTR、LINE的共存，体现了转座子演化中的“模块化拼装”（modular evolution）规律。逆转录酶（RT）充当其中的共享模块。在十数亿年的演化史中，核心RT反复与不同来源的DNA切割或整合模块发生重组：与DDE整合酶结合演化出LTR反转录转座子，与APE/REL内切酶结合演化出LINE，与GIY-YIG内切酶结合演化出PLE，与源自噬菌体的酪氨酸重组酶结合则演化出DIRS。

既然DIRS和PLE在真核生物早期就已广泛存在，为何在陆生植物（尤其是被子植物）演化辐射过程中大面积消失？这通常归因于三重演化过滤机制的叠加。首先是低拷贝状态下的随机丢失（stochastic loss）：与单次爆发即可产生数万个拷贝的*Gypsy*和*Copia*不同，DIRS和PLE在大多数宿主基因组中长期维持着极低的拷贝数（往往仅存数个至数十个拷贝），在植物漫长的物种分化、种群瓶颈以及全基因组复制后的二倍体化基因丢失过程中，这类低拷贝元件极易因遗传漂变或随机大片段缺失而被彻底抹除。

其次是基因组内部的生态位竞争。被子植物基因组中LTR反转录转座子的扩增能力很强，且伴随极高的不等同源重组清除速率，导致整个基因组DNA的周转速度极快；未能演化出高效扩增策略或异染色质靶向躲避机制的DIRS和PLE，在生态位竞争中处于劣势。此外，陆生植物演化出的多层次小RNA与DNA甲基化沉默网络（尤其是RdDM通路）对低拷贝入侵元件具有很高的识别与封锁效率，一旦仅存的几个自主型DIRS或PLE拷贝被彻底甲基化锁定，整个目就会在该植物谱系中走向不可逆的灭绝。不过，在部分谱系中也不排除经由真菌、昆虫或寄生植物介导的偶然水平转移（HTT）重新引入这些特殊元件的可能性。

### 3.3.4 常规注释流程中易被漏检的原因与识别策略

自动化注释流程极易漏检这两类元件。在植物基因组学与生物信息学实践中，当前主流的全基因组转座子注释管线对DIRS和PLE存在系统性盲区；在声称某物种基因组中不含DIRS或PLE之前，必须先排除注释工具漏检造成的方法学假象。常规注释流程失效主要源于四个技术瓶颈：

1. 结构预测算法的前提假设与这两类元件不匹配。EDTA、LTR_retriever等常用植物基因组注释整合工具在预测Ⅰ类元件时，核心结构搜索模块专门针对经典LTR反转录转座子设计，严格搜寻相距1至15 kb、方向相同、末端为`TG...CA`且两侧带有4至6 bp TSD的成对重复序列。DIRS和PLE均不满足这些条件。DIRS两端为反向重复（ITR）或分裂正向重复（SDR）且完全没有TSD，PLE的pLTR长度和方向高度不稳定、TSD长度波动也很大，因此两类元件在结构预测第一步就会被直接过滤淘汰。
2. 从头重复序列聚类受限于拷贝数阈值。像RepeatModeler（底层调用RECON和RepeatScout）这类不依赖预设结构特征的从头预测工具，通过寻找基因组中高频重复出现的*k*-mer或局部比对簇来构建一致性序列。然而，DIRS和PLE即便存在于植物基因组中，往往也仅有1至5个拷贝且多为退化片段，无法达到从头聚类算法所需的最低拷贝数阈值，因而在构库阶段即被当作单拷贝宿主序列忽略。
3. 公共参考数据库的植物条目覆盖不足。在Repbase和Dfam等公共数据库中，植物来源的DIRS和PLE精修条目寥寥无几。由于非编码区演化极快，直接用动物（如果蝇、斑马鱼）或黏菌的DIRS/PLE核苷酸序列去对植物基因组进行RepeatMasker同源比对，其灵敏度几乎为零。
4. 分类规则缺失易造成错误归类。即便个别拷贝数稍高的DIRS或PLE片段偶然被从头预测工具捕获，由于常规分类器缺乏针对酪氨酸重组酶或GIY-YIG结构域的判别规则，这些序列也极易被错误标为`Unknown`、`LTR/unknown`，甚至因DIRS具有末端反向重复序列而被标为`DNA/TIR`，混迹于庞大的未分类列表之中。

若研究目标是全面普查某一植物类群（例如跨越整个葡萄科或更广泛的双子叶植物谱系）中反转录转座子的深层演化历史，不能仅依赖常规的EDTA或RepeatModeler汇总表，而应采用基于蛋白质结构域轮廓隐马尔可夫模型（profile HMM）的靶向挖掘策略。具体流程分为三步。首先将目标基因组进行六阅读框翻译，或提取全基因组预测的重复序列与长开放阅读框；其次使用HMMER等高灵敏度蛋白域搜索工具，专门针对酪氨酸重组酶（YR）、GIY-YIG核酸内切酶以及TERT样逆转录酶等特征性保守结构域开展全基因组扫描；最后对筛出的阳性候选位点提取上下游各5至10 kb的侧翼序列，通过点阵图（dotplot）人工核查是否存在ITR/SDR/ICR（DIRS特征）或pLTR与可变TSD（PLE特征），并结合RT结构域系统发育树进行最终确证。

## 本章参考文献

- doi:10.1038/nrg2165
- Ong-Abdullah, M., Ordway, J. M., Jiang, N., et al. (2015). Loss of Karma transposon methylation underlies the mantled somaclonal variant of oil palm. *Nature*. doi:10.1038/nature15365

---

## 补充图（开放来源与机制示意）

![F ch03 line tprt sine](../figures/external_20261224/F_ch03_line_tprt_sine.png)

***图 3.2 | 非 LTR 反转录转座子：LINE 的靶位点引物反转录（TPRT）与 SINE 的反式搭便车机制。** **a**，自主型 LINE（L1 型）与非自主型 SINE 的结构比较：完整 LINE 与 SINE 两侧均带 TSD，含内部启动子的 5'-UTR、编码 RNA 分子伴侣的 `ORF1`、编码核酸内切酶（EN）与反转录酶（RT）的 `ORF2`、3'-UTR 及 poly(A) 尾；SINE 无蛋白编码框，仅由源自 tRNA/7SL 的 RNA 聚合酶 III 内部启动子（A/B 盒）、中央主体区以及模拟 LINE 的 3' 尾与 poly(A) 构成。**b**，靶位点引物反转录（TPRT）四步过程：（1）ORF2p 核酸内切酶在富含 AT 的宿主靶序列（`5'-TTTT/AA-3'`）下链制造单链切口，暴露出游离的 3'-OH；（2）LINE mRNA 的 poly(A) 尾与切口处暴露的富 T 突出端配对；（3）ORF2p 反转录酶直接以宿主基因组 3'-OH 为引物，沿 5'→3' 方向合成第一链 cDNA；（4）第二链切口、第二链合成与缺口修复在插入位点两侧形成 TSD；反转录酶常在到达 5' 端前提前脱落，导致基因组中大量 LINE 拷贝表现为 5' 端截短。**c**，SINE 的反式寄生（搭便车）机制：SINE RNA 缺乏自身的 `ORF1`/`ORF2`，凭借与 LINE 相似的 3' 尾和 poly(A) 序列在反式条件下招募 LINE 编码的 ORF2p（EN+RT），组装为 SINE RNP 复合物并借用同一条 TPRT 通路完成整合。数据来源：基于第 3 章（3.2.1–3.2.3 节）LINE 与 SINE 转座机制绘制的概念示意图。*
来源：Original mechanism schematic created for TE-Lib；许可：CC BY 4.0。

![F ch03 ltr lifecycle v2](../figures/external_20261224/F_ch03_ltr_lifecycle_v2.png)

***图 3.2 | 自主型 LTR 反转录转座子的结构比较（*Ty1/Copia* 与 *Ty3/Gypsy*）及“复制—粘贴”转座生命周期。** **a**，两类主要自主型 LTR 反转录转座子的完整结构对照：两端均为 4–6 bp 靶位点重复（TSD）及同向重复的 5'-LTR 与 3'-LTR，紧邻 5'-LTR 下游为引物结合位点（PBS），紧邻 3'-LTR 上游为多聚嘌呤区（PPT），内部编码结构蛋白基因 *gag* 与酶学多聚蛋白基因 *pol*。两类元件的诊断性鉴别特征在于 *pol* 内部结构域排列顺序的反转：*Ty1/Copia*（`RLC`）的 *pol* 依次编码 `PR–INT–RT–RH`（整合酶 `INT` 位于 `RT–RH` 之前），而 *Ty3/Gypsy*（`RLG`）的 *pol* 依次编码 `PR–RT–RH–INT`（`INT` 位于 `RT–RH` 之后，且仍完整包含在 *pol* 编码框内）。**b**，胞核与胞质区室化的五步“复制—粘贴”生命周期：（1）细胞核内宿主 RNA 聚合酶 II（Pol II）转录供体位点产生全长 RNA，原始拷贝保持完整；（2）全长 RNA 经核孔出核并翻译产生 Gag 与 Pol 蛋白，组装为病毒样颗粒（VLP）；（3）VLP 内完成反转录，合成两端 5'-LTR 与 3'-LTR 序列完全一致的线性双链 cDNA——其中左侧宿主 tRNA 结合于 `PBS` 引导负链（第一链）cDNA 合成，右侧抗 RNase H 的 `PPT` 片段引导正链（第二链）DNA 合成；（4）双链 cDNA 与整合酶形成前整合复合物（PIC）经核孔入核；（5）整合酶在新宿主靶位点产生交错切口并完成整合，宿主 DNA 修复形成新的 4–6 bp TSD，实现基因组拷贝数净增 1（+1 net copy）。数据来源：基于第 3 章（3.1 节）LTR 反转录转座子结构与转座机制绘制的概念示意图。*
来源：Original mechanism schematic created for TE-Lib；许可：CC BY 4.0。

![SCH ch03 dirs ngaro structure](../figures/external_20261224/SCH_ch03_dirs_ngaro_structure.png)

*SCH_ch03_dirs_ngaro_structure.png（Camilla Borges Gazolla; Adriana Ludwig; Joana de Moura Gama; Daniel Pacheco Bruschi; J. Birchler (2021（卷期 2022）). Evolutionary dynamics of DIRS-like and Ngaro-like retrotransposons in Xenopus laevis and Xenopus tropicalis genomes. [Gazolla et al., G3 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC9210276/). doi:10.1093/g3journal/jkab391；PMC9210276 (Figure 2)，CC BY 4.0）。*
来源：Camilla Borges Gazolla; Adriana Ludwig; Joana de Moura Gama; Daniel Pacheco Bruschi; J. Birchler (2021（卷期 2022）). Evolutionary dynamics of DIRS-like and Ngaro-like retrotransposons in Xenopus laevis and Xenopus tropicalis genomes. [Gazolla et al., G3 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC9210276/). doi:10.1093/g3journal/jkab391；PMC9210276 (Figure 2)；链接：[https://doi.org/10.1093/g3journal/jkab391](https://doi.org/10.1093/g3journal/jkab391)；许可：CC BY 4.0。

![SCH ch03 ltr structural types solo ltr](../figures/external_20261224/SCH_ch03_ltr_structural_types_solo_ltr.png)

*SCH_ch03_ltr_structural_types_solo_ltr.png（Fan-Chun Zeng; You-Jie Zhao; Que-Jie Zhang; Li-Zhi Gao (2017). LTRtype, an Efficient Tool to Characterize Structurally Complex LTR Retrotransposons and Nested Insertions on Genomes. [Zeng et al., Frontiers in Plant Science 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5379124/). doi:10.3389/fpls.2017.00402；PMC5379124 (FIGURE 1)，CC BY（原文许可文字未写版本号））。*
来源：Fan-Chun Zeng; You-Jie Zhao; Que-Jie Zhang; Li-Zhi Gao (2017). LTRtype, an Efficient Tool to Characterize Structurally Complex LTR Retrotransposons and Nested Insertions on Genomes. [Zeng et al., Frontiers in Plant Science 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5379124/). doi:10.3389/fpls.2017.00402；PMC5379124 (FIGURE 1)；链接：[https://doi.org/10.3389/fpls.2017.00402](https://doi.org/10.3389/fpls.2017.00402)；许可：CC BY（原文许可文字未写版本号）。

![SCH ch03 nonltr insertion line sine structures](../figures/external_20261224/SCH_ch03_nonltr_insertion_line_sine_structures.png)

*SCH_ch03_nonltr_insertion_line_sine_structures.png（Connor A. Horton; Kathleen Collins (2026). Mechanism-Guided Bioinformatic Analysis of Non-LTR Retrotransposon Insertions: From Molecular Archaeology to De Novo Experimental Systems. [Horton & Collins, Viruses 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13808252/). doi:10.3390/v18111219；PMC13808252 (Figure 1)，CC BY 4.0）。*
来源：Connor A. Horton; Kathleen Collins (2026). Mechanism-Guided Bioinformatic Analysis of Non-LTR Retrotransposon Insertions: From Molecular Archaeology to De Novo Experimental Systems. [Horton & Collins, Viruses 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13808252/). doi:10.3390/v18111219；PMC13808252 (Figure 1)；链接：[https://doi.org/10.3390/v18111219](https://doi.org/10.3390/v18111219)；许可：CC BY 4.0。

![SCH ch03 solo ltr ectopic recombination](../figures/external_20261224/SCH_ch03_solo_ltr_ectopic_recombination.png)

*SCH_ch03_solo_ltr_ectopic_recombination.png（E. Kejnovsky; P. Jedlicka; M. Lexa; Z. Kubat (2025). Factors determining chromosomal localization of transposable elements in plants. [Kejnovsky et al., Plant Biology 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12477314/). doi:10.1111/plb.70057；PMC12477314 (Fig. 3)，CC BY 4.0）。*
来源：E. Kejnovsky; P. Jedlicka; M. Lexa; Z. Kubat (2025). Factors determining chromosomal localization of transposable elements in plants. [Kejnovsky et al., Plant Biology 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12477314/). doi:10.1111/plb.70057；PMC12477314 (Fig. 3)；链接：[https://doi.org/10.1111/plb.70057](https://doi.org/10.1111/plb.70057)；许可：CC BY 4.0。

![OA ch03 line1 tprt 2023 fig1 orf2p structure cryoem](../figures/external_20261224/OA_ch03_line1_tprt_2023_fig1_orf2p_structure_cryoem.png)

*机制示意图 + 冷冻电镜结构。Fig. 1 from Thawani et al., Nature 2023（2023-12-14 发表；Europe PMC 记为 2024）. https://doi.org/10.1038/s41586-023-06933-5. CC BY 4.0.*
来源：Thawani A, Florez Ariza AJ, Nogales E, Collins K. Nature 2023（2023-12-14 发表；Europe PMC 记为 2024）. DOI: https://doi.org/10.1038/s41586-023-06933-5 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC10830416/ (Fig. 1。原图注开头：In vitro TPRT activity and cryo-EM structures of human L1 ORF2p RNPs.)；许可：CC BY 4.0。

![P ch03 drosophila melanogaster](../figures/external_20261224/P_ch03_drosophila_melanogaster.jpg)

*黑腹果蝇（*Drosophila melanogaster*）成虫。 copia、gypsy 等 LTR 反转录转座子和 P 元件的许多研究都以果蝇为材料。照片：Alexis，CC BY 4.0，来源：Wikimedia Commons。*
来源：https://commons.wikimedia.org/wiki/File:Drosophila_melanogaster_53362116.jpg；许可：CC BY 4.0。

