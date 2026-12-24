# 第6章 基因组演化与转座子动力学

## 6.1 转座子爆发、清除与基因组大小演化

### 6.1.1 基于完整LTR分歧度的插入时间估算：$T = K / (2r)$ 推导与误差来源

DNA分子无法形成常规形态化石。演化生物学重建远古事件通常依赖化石记录，而Ⅰ类LTR反转录转座子的反转录机制为基因组研究提供了分子钟。如第3.1.3节所述，在病毒样颗粒中完成两次链转移合成双链cDNA时，新生成转座子的5'-LTR与3'-LTR以同一段RNA区段为模板复制而来。因此，在转座子刚刚整合进宿主染色体时（$t = 0$），其5'-LTR与3'-LTR的核苷酸序列在理论上100%相同（极少数由逆转录酶单次复制错误引入的错配可忽略不计）[待确认]。

插入完成后，绝大多数LTR反转录转座子迅速遭受宿主表观遗传沉默，不再承担编码或调控功能。两端LTR随即独立进入中性演化轨道。二者各自以宿主基因组的中性核苷酸替代率 $r$（单位通常为每次替换/位点/年）随机积累点突变。经过时间 $T$ 后，5'-LTR积累的期望替代数为 $rT$，3'-LTR独立积累的期望替代数同样为 $rT$。二者之间观测到的总演化分歧度（即每个位点的平均核苷酸替代数）$K$ 等于两条独立演化支路长度之和：

$$K = rT + rT = 2rT$$

移项即可得到插入时间 $T$。估算完整LTR反转录转座子插入时间的经典分子钟公式由SanMiguel等人于1998年在研究玉米基因组时率先系统应用[待确认]：

$$T = \frac{K}{2r}$$

实际计算时，不能直接用5'-LTR与3'-LTR比对后的不同碱基比例（$p$-distance）代替 $K$。同一位点可能反复发生替换。这种多次重复替换（multiple hits）会系统性低估古老元件的插入年代。因此，生物信息学流程通常采用**Kimura双参数模型**（Kimura 2-parameter model，简称K2P）校正观测差异。该模型区分转换（transition，嘌呤与嘌呤或嘧啶与嘧啶间的替换，比例记为 $P$）和颠换（transversion，嘌呤与嘧啶间的替换，比例记为 $Q$），计算公式为：

$$K = -\frac{1}{2}\ln(1 - 2P - Q) - \frac{1}{4}\ln(1 - 2Q)$$

$T = K / (2r)$ 是植物比较基因组学绘制转座子爆发年代分布图的标准工具。但估算出的绝对年代存在两大误差来源。解读诸如距今120万年前爆发这类结果时，必须排查以下两类偏差。

第一类误差来自中性替代率 $r$ 的选取偏倚与跨物种差异。分母 $2r$ 直接决定时间标尺。转座子所处的非编码异染色质区，其突变率往往不同于蛋白质编码基因的同义替代位点（$K_s$）。植物研究中的经典文献常沿用禾本科草本植物（如水稻、玉米）的替代率（约 $1.3 \times 10^{-8}$ 次替换/位点/年，约为禾本科基因同义替代率的两倍），或拟南芥的替代率（约 $7 \times 10^{-9}$ 次替换/位点/年）[待确认]。多年生木本植物（如杨树、柑橘和本书的范例物种葡萄）世代周期远长于一年生草本植物，每年累积的生殖细胞分裂次数较少，实际年均中性替代率明显低于草本植物（通常在 $2 \times 10^{-9}$ 至 $7 \times 10^{-9}$ 次替换/位点/年之间波动）[待确认]。分析葡萄基因组时若套用禾本科的 $1.3 \times 10^{-8}$ 参数，就会将葡萄历史上真实的转座子爆发年代系统性压缩一半甚至更多，进而在关联古气候事件或物种分化节点时得出错误结论。此外，高度甲基化的转座子富含5-甲基胞嘧啶，容易发生自发脱氨，导致 $\text{C}\to\text{T}$（互补链为 $\text{G}\to\text{A}$）的高频转换，进一步加快局部表观突变率。

第二类误差是元件内基因转换（intra-element gene conversion）导致的年代低估。基因转换指DNA双链断裂修复过程中同源序列之间的非互惠信息拷贝。同一条LTR反转录转座子的5'-LTR与3'-LTR高度同源，演化过程中可能发生基因转换，使一侧LTR的局部区段被另一侧LTR的序列直接覆盖重写。这种同质化事件会抹平两端LTR原本积累的碱基差异，使测得的 $K$ 值异常偏小，导致一个原本插入于数百万年前的古老元件被误判为近期才插入的年轻拷贝[待确认]。此外，部分LTR元件在整合后可能与邻近同源拷贝发生异位重组形成嵌合体，使其5'-LTR和3'-LTR源自不同母本，反而造成 $K$ 值异常虚高。因此，单拷贝的绝对年龄并不可靠。利用 $T = K / (2r)$ 推断物种演化史时，应以整个家族大量完整拷贝的分布峰值作为宏观趋势参考。

![Dating an LTR insertion](../../figures/guide/te_ltr_age_concept_v2.png)

*图：用两端 LTR 估计 LTR 反转录转座子的插入时间：插入时两端相同，此后各自独立积累替换，因此 K = 2rT，T = K/(2r)。演示数字取自 `testdata/ltr_age.tsv`（由 `scripts/01_ltr_insertion_age.py` 在不给替代率时写出）。示意图，为本仓库绘制。*

![Earl Grey summary and repeat landscape](../../figures/guide/published/earlgrey_2024_fig2.jpg)

*图：Earl Grey 对一个 840 Mb 模拟基因组的输出示例：各类转座子占基因组的比例（a），以及重复景观图，即基因组占比对与家族一致性序列的 Kimura 距离（CpG 校正）作图，越靠右越年轻（b）。原图未修改，引自 Baril T、Galbraith J、Hayward A（2024），Earl Grey: a fully automated user-friendly transposable element annotation and analysis pipeline，Molecular Biology and Evolution 41:msae068，Fig. 2，doi:10.1093/molbev/msae068，PMC11003543，许可 CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/)。*

### 6.1.2 “膨胀与收缩”平衡模型：爆发、不等同源重组与非法重组

20世纪90年代末，玉米等大型植物基因组中陆续发现大量近期爆发的LTR反转录转座子。由于Ⅰ类转座子采用“复制-粘贴”机制只增不减，学界一度担忧植物基因组是否注定走向“单行道式的肥胖之路”（one-way ticket to genomic obesity）[待确认]。比较基因组学很快推翻了这一担忧。植物基因组大小在生命之树上既能剧烈扩张，也能显著收缩。Bennetzen与Devos等人据此提出了**“膨胀与收缩”（obesity and diet）动态平衡模型**，指出物种基因组大小属于动态特征，由转座子阶段性爆发（膨胀动力）与DNA重组介导的序列清除（收缩动力）两股相互拮抗的力量共同决定[待确认]。

转座子扩增很少匀速线性推进。在膨胀一端，它通常表现为**脉冲式阶段性爆发**（episodic bursts）：经历数百万年的平静期后，环境剧变、种间杂交、多倍化或表观遗传防御的短暂漏洞都可能打破平衡，使某一个或少数几个LTR反转录转座子家族在几十万年内呈指数级扩增，向基因组中增加数以万计的新拷贝，令单倍体基因组在极短地质时间内膨胀数倍。

在收缩一端，清除主要依赖两类机制。第一类是**不等同源重组**（unequal homologous recombination）。如第3.1.4节所述，同一条完整LTR转座子两端的5'-LTR与3'-LTR具有高度序列一致性，元件内同源重组会将整个内部编码区（通常占元件全长的70%至90%）环化切除，仅在染色体上留下一个短小的solo-LTR。分布在同一条染色体上相距不远的两个同向同源转座子拷贝之间，也会发生不等同源重组，将两个转座子之间的整个大片段基因组区域一并删除。不等同源重组能快速缩减植物基因组，但受限于局部染色体的重组率以及两端LTR的长度与相似度；一旦LTR因古老突变而分歧过大，或位于重组受抑制的着丝粒区，该机制的效率便会急剧下降。

第二类机制是**非法重组**（illegitimate recombination）。2002年，Devos等人通过对拟南芥和水稻基因组中大量残缺LTR元件的精细比对，揭示了这种不依赖长同源序列、却在植物基因组收缩中起决定性作用的机制[待确认]。非法重组主要指在DNA双链断裂修复（如非同源末端连接NHEJ或微同源介导的末端连接MMEJ）或DNA复制叉滑动过程中，由极短微同源序列（仅1至15 bp）介导的随机小片段缺失。与不等同源重组一次切除数kb内部区域不同，非法重组每次通常仅删除几十bp到几百bp，且发生位置随机，既可切在LTR内部，也可跨越转座子边界。这类事件持续在全基因组发生。由于不受染色体重组率和序列同源长度的限制，非法重组能够逐步降解古老的完整转座子乃至solo-LTR，最终将其清除。

不同植物物种基因组大小的悬殊差异，直接取决于上述膨胀速率与清除速率的比值。在拟南芥和水稻中，极高的非法重组与不等同源重组速率使转座子DNA的半衰期极短，其中拟南芥的大部分LTR元件在插入后不到数百万年就会被清除殆尽，从而维持了高度紧凑的小基因组。裸子植物的情况截然不同。在挪威云杉（*Picea abies*，单倍体基因组约20 Gb）等部分裸子植物中，除存在古老的转座子积累外，不等同源重组和非法重组的清除速率极其缓慢，导致数千万年前的古老LTR元件长期堆积而难以排出，形成了极其庞大的基因组[待确认]。

### 6.1.3 近缘物种基因组大小剧烈分化的演化案例

近缘物种比较直接验证了这一平衡模型。当两个亲缘关系极近、染色体倍性完全相同、分化时间仅数百万年的同属植物在基因组大小上相差两倍甚至三倍以上时，全基因组测序几乎都指向同一个原因：少数优势LTR反转录转座子家族发生了谱系特异性的近期爆发。

稻属（*Oryza*）植物提供了植物基因组学中的经典案例。栽培稻（*Oryza sativa*，AA基因组）的单倍体基因组大小约为380至430 Mb，而与其同属的澳大利亚野生稻（*Oryza australiensis*，EE基因组）虽同为二倍体（$2n = 24$），其单倍体基因组大小却高达约965 Mb，比栽培稻膨胀了两倍以上[待确认]。多出的序列来源高度集中。2006年，Piegu等人解析*O. australiensis*基因组后发现，该物种多出的超过400 Mb DNA既与全基因组复制无关，也未见所有转座子均匀扩张，几乎完全由三个LTR反转录转座子家族（*RIRE2*、*Kangourou*和*Wallabi*）在过去约300万年内的剧烈爆发所贡献，仅这三个家族就累计产生了超过9万个拷贝，占据了*O. australiensis*全基因组的约60%[待确认]。

双子叶植物和其他作物近缘种中同样常见类似现象。在棉属（*Gossypium*）二倍体物种中，不同基因组类型的单倍体大小从约880 Mb（如D基因组的雷蒙德氏棉 *G. raimondii*）跨越至约2.5 Gb（如K基因组物种），相差近三倍，其主要驱动力同样是以*Gorge3*为代表的极少数*Gypsy*类LTR反转录转座子家族在不同谱系中的差异性扩增与清除[待确认]。玉米与高粱的对比也很典型。在玉米（*Zea mays*，约2.3 Gb）与其近缘种高粱（*Sorghum bicolor*，约730 Mb）的比较中，尽管二者均经历过共同的祖先演化史且玉米多经历了一次古四倍化，但玉米基因组在过去数百万年内由少数大型*Gypsy*和*Copia*家族（如*Opie*、*Ji*、*Huck*、*Cinful-Zeon*等）驱动的剧烈爆发，仍是其基因组远大于高粱的主要原因[待确认]。

葡萄的基因组分化幅度相对温和。在葡萄属（*Vitis*）中，不同野生种（如北美种、东亚种）与欧亚栽培葡萄（*V. vinifera*）的单倍体基因组大小总体维持在450至600 Mb区间，未出现稻属或棉属那样数倍的极端分化。不过，不同葡萄物种及单倍型之间依然存在数十Mb乃至上百Mb的基因组大小差异，这些差异同样高度集中在特定*Gypsy*和*Copia*亚家族的近期谱系特异性扩增，以及着丝粒周边重复序列的动态消长上。

### 6.1.4 有效群体大小（$N_e$）与交配系统对转座子积累的群体遗传学影响

所有植物都具备转座子爆发的潜力与重组清除的机制，但为何部分物种能够有效压制转座子，另一些物种却放任其持续积累？这一问题需要从群体遗传学角度回答。2003年，Michael Lynch与John Conery提出**突变-灾难/有效群体大小假说**（mutational-hazard hypothesis），将基因组大小与转座子丰度的宏观演化直接与**有效群体大小**（effective population size，$N_e$）挂钩[待确认]。根据群体遗传学基本理论，一个轻微有害突变（选择系数为 $s < 0$，例如不直接破坏编码区但增加了复制负担或潜在异位重组风险的转座子插入）在群体中的命运，取决于乘积 $|2N_e s|$（二倍体生物）与1的相对大小。当物种的 $N_e$ 极大时（如细菌、单细胞真核生物或广泛分布的昆虫），即使转座子插入带来的适应度代价 $|s|$ 极其微弱，$|2N_e s| \gg 1$ 依然成立，纯化选择能够识别并将其高效清除。当物种的 $N_e$ 较小时（如大型哺乳动物、多年生木本植物或经历严重驯化瓶颈的作物），遗传漂变的力量明显增强；只要 $|2N_e s| < 1$，轻微有害的转座子插入在群体中就会呈近中性（effectively neutral）行为，纯化选择难以起效，这些转座子便能凭借遗传漂变随机升高频率甚至固定下来，导致基因组逐渐膨胀。

在高等植物中，**交配系统**（mating system，即自花授粉/自交与异花授粉/异交的转变）是调节 $N_e$ 与重组效率最剧烈的生物学因子，对转座子积累产生相互拮抗的双向效应[待确认]。一方面，自交会削弱纯化选择的效率。从异交转变为高度自交（如拟南芥 *A. thaliana* 与其异交近缘种 *A. lyrata* 的对比），会直接使有效群体大小 $N_e$ 至少减半；同时，高度纯合导致有效重组率大幅下降，引发强烈的背景选择和希尔-罗伯逊干扰（Hill-Robertson interference）。这削弱了纯化选择清除轻微有害转座子插入的能力，理论上有利于转座子在基因组中积累。

另一方面，自交也会抑制转座子扩散。在异交群体中，一个新插入的隐性有害转座子可以长期以杂合状态隐藏在基因组中逃避选择；在高度自交群体中，纯合化过程极其迅速，任何具有隐性有害效应的转座子都会立刻暴露在纯化选择之下而被淘汰，异位重组风险也相应受到限制。在群体传播层面，异交允许活跃的转座子通过花粉和有性杂交迅速扩散到整个物种的所有谱系中；自交则将转座子困在孤立的纯系内部，如果某个纯系中的转座子过度活跃导致宿主适应度崩溃，该转座子就会随宿主纯系一同灭绝，从而在谱系选择层面压制高活性转座子的演化。

对于葡萄、马铃薯、香蕉、木薯和柑橘这类长期依赖**无性克隆繁殖**（clonal propagation）的多年生作物，群体遗传学动力学又呈现第三种格局。无性繁殖同样存在双向制约。由于长期缺乏减数分裂重组，无性繁殖体细胞谱系无法通过有性重组剥离有害插入，理论上容易像穆勒棘轮（Muller's ratchet）一样持续积累杂合状态的体细胞转座子负荷（TE load）。不过，无性繁殖也彻底阻断了转座子通过有性杂交在品种间水平扩散的通道。

## 6.2 基因组区室化分布与嵌套插入

### 6.2.1 染色体上的非均匀分布规律：异染色质与常染色质臂的分化

转座子在染色体上并非均匀随机分布。在全基因组尺度上沿染色体从一端端粒扫描至另一端端粒，以滑动窗口统计不同类别转座子的密度分布，几乎在所有已测序的高等植物（包括拟南芥、水稻、玉米、大豆和葡萄）中，都能观测到高度规律的**基因组区室化**（compartmentalization）分布格局，不同超家族各自占据着不同的染色体生态位。宏观上，植物染色体可分为两大区室：着丝粒与近着丝粒异染色质区（centromeric and pericentromeric heterochromatin），以及基因丰富的常染色质臂（gene-rich euchromatic arms），二者的转座子组成呈现出鲜明反差。

*Ty3/Gypsy*超家族强烈富集于低重组率的着丝粒与近着丝粒异染色质区。在绝大多数植物染色体上，*Gypsy*元件的密度曲线呈典型的单峰分布，在着丝粒及两侧宽阔的近着丝粒区域升至极高水平（常占据局部DNA总量的70%至90%），而在远离着丝粒的染色体臂末端迅速回落。这一区域的染色质环境高度特化。此处蛋白质编码基因极度稀疏，组蛋白H3K9me2和DNA甲基化高度密集，减数分裂重组率几乎为零。

常染色质臂的转座子组成明显不同。*Ty1/Copia*超家族、MITEs与经典TIR DNA转座子更倾向分布于基因丰富的常染色质臂。与*Gypsy*的中心聚集相反，MITEs（如*Tourist*和*Stowaway*）和许多短小DNA转座子的密度曲线与蛋白质编码基因的密度高度正相关，在染色体两臂呈双峰或多峰富集，紧贴基因的启动子、内含子和3' UTR分布。*Ty1/Copia*超家族的分布相对分散和均衡，它们在常染色质臂上的相对占比明显高于*Gypsy*，经常穿插在基因间区之中，尽管部分古老退化的*Copia*拷贝也会在近着丝粒区积累。

这种宏观区室化格局在不同基因组大小的植物中存在梯度变化。拟南芥等紧凑小基因组的边界最为锐利。在拟南芥中，异染色质与常染色质的物理边界极为清晰，绝大多数转座子局限于近着丝粒区和端粒异染色质节（heterochromatic knob）内，常染色质臂几乎全为基因区。在玉米、小麦等大型基因组中，由于海量LTR转座子在全基因组范围内爆发，基因丰富的常染色质臂也变成了基因岛屿穿插于大量转座子之间的镶嵌格局；即便如此，着丝粒区与染色质臂之间在*Gypsy*与MITEs/DNA转座子相对比例上的区室分化依然清晰可辨。栽培葡萄（约500 Mb）的染色体区室化格局介于拟南芥与玉米之间，其19条染色体均具有清晰的近着丝粒*Gypsy*富集带与常染色质臂基因和MITEs富集区。

### 6.2.2 插入偏好性与插入后纯化选择的相对贡献辨析

面对染色体上显著的区室化分布，演化生物学长期围绕一个机制问题展开辨析：这种非均匀分布究竟源于转座子在整合瞬间主动选择位点（插入偏好性假说，insertion preference），还是源于转座子随机插入后遭受自然选择的差异化清除（插入后纯化选择假说，post-insertional purifying selection）？区分二者需比较不同年代的拷贝。研究者通过对比全新插入（*de novo* insertions）或极年轻拷贝的分布格局与古老固定拷贝的分布格局来拆解这两种力量。全新插入尚未经历漫长的自然选择过滤，其分布直接反映转座子酶学机器的原始插入偏好；古老拷贝与全新插入分布之间的差值，则定量刻画了纯化选择与重组清除的长期作用。

拟南芥、水稻、玉米及酵母的实验与基因组学证据表明，两种机制因转座子超家族而异，共同塑造了最终的染色体图谱。先看插入偏好性主导的情形。最确凿的证据来自*Ty3/Gypsy*超家族中的*Chromovirus*分支（如*Tekay*、*CRM*等亚谱系）。如第3.1.2节所述，这类元件的整合酶C端携带特异性识别异染色质H3K9me2或着丝粒组蛋白CENH3的色质结构域（chromodomain）。生化实验和全新插入追踪证实，它们在整合瞬间就主动避开常染色质基因区，直接投向着丝粒与近着丝粒异染色质区。反之，水稻中的活跃MITE元件*mPing*以及玉米中的*Mutator*和*Ac*/*Ds*，在全新插入实验中即表现出强烈的常染色质与基因侧翼（特别是开放染色质、低甲基化、富含AT的启动子区）插入偏好[待确认]。

缺乏色质结构域的普通LTR反转录转座子则主要由插入后纯化选择与重组清除主导。对于拟南芥中的*ONSEN*、*EVD*以及水稻*Tos17*，实验诱导的全新插入高度偏好染色质开放的常染色质基因区，因为开放染色质更容易被整合前复合物接触。然而，自然界中这些家族的古老拷贝大多残留在近着丝粒异染色质区。这一分布反转由两股力量共同驱动。一方面是纯化选择的清除：插入常染色质基因内部或启动子区的转座子，容易破坏基因功能或引发异染色质扩散而沉默邻近基因，因而承受强烈负选择并在群体中被迅速淘汰；偶然落入基因稀疏的近着丝粒区的拷贝几乎无害，得以长期幸存。另一方面是局部重组率差异（Hill-Robertson效应与solo-LTR清除）：常染色质臂具有极高的减数分裂重组率，既提高了纯化选择剥离有害插入的效率，也大幅加速了不等同源重组将完整LTR元件切除为solo-LTR的速度；近着丝粒区重组率极低，几乎不发生不等同源重组，转座子落入此地后难以被清除，得以长期堆积并不断被后续插入层层掩埋。

### 6.2.3 嵌套插入的形成机制与局部相对演化年代重建

在大型植物基因组（如玉米、小麦、大麦）以及中等大小植物（如葡萄）的近着丝粒异染色质区，转座子密度极高，在物理结构上常形成多层复合的**嵌套插入**（nested insertion）。所谓嵌套插入，是指一个较年轻的转座子（B）直接插入早已存在于基因组中的较古老转座子（A）内部，将原本连续的元件A从中间一分为二；随后，更年轻的转座子（C）又可能插入B的内部，形成三层、四层甚至多达七八层的复合嵌套结构[待确认]。这种高频嵌套源于两大客观条件。其一，在近着丝粒区和宽阔的基因间区，转座子已占据超过80%的物理空间，新整合的转座子按概率极易落在已有转座子的内部序列中。其二，插入已沉默的古老转座子内部对宿主基因完全无害，属于中性安全区，因此能够逃避纯化选择而完整保留下来。

在演化生物学和比较基因组学中，嵌套插入构成了记录局部染色体演化历史的基因组地层学档案（genomic stratigraphy）。正如地质学家依据沉积岩层的上下叠压关系（越靠上的岩层越年轻）判断地质年代，基因组学家也可依据嵌套插入的物理拓扑结构重建局部染色体区域的相对演化年代。这一重建方法依赖明确的拓扑判据。如果转座子B完整插入在转座子A的内部，B的两侧带有属于A序列的TSD，而被打断的A的左半段与右半段拼接起来恰好能还原为一条完整的A元件，就可以无歧义地断定A的插入时间早于B（$T_A > T_B$）。

地层学法则的一大优势在于跨类别定年。它能够为无法使用LTR分子钟定年的转座子（例如缺乏成对LTR的DNA转座子、MITEs、LINE、solo-LTR或高度退化的古老碎片）提供可靠的相对年代锚点。如果一个DNA转座子插在两个已知LTR插入年代（例如 $T_1 = 2.0\text{ Ma}$ 与 $T_2 = 0.5\text{ Ma}$）的LTR元件之间，就能将其爆发时间框定在0.5至2.0百万年之间。对于LTR嵌套于LTR内部的组合，研究者还可以分别用 $T = K / (2r)$ 独立计算外层宿主LTR和内层插入LTR的插入年代，从而校验分子钟结果。1998年，SanMiguel等人解析了玉米*Adh1*基因座长达225 kb的区段，发现绝大多数嵌套LTR组合的分子钟估算年代都严格满足外层老、内层新的地层学逻辑，这既证实了玉米基因组在过去数百万年内经历过剧烈的LTR扩张，也为LTR分子钟方法的可靠性提供了独立的交叉验证[待确认]。

嵌套插入同时带来了注释算法难题。当一条完整的古老转座子被两三个年轻转座子打断成四五段互不相连的碎片后，常规同源比对软件（如RepeatMasker）会将其误报为四五个独立的短小片段，从而严重高估片段化拷贝数、低估完整拷贝比例。因此，高级注释流程通常需要专门的嵌套重组与碎片缝合算法（defragmentation）来还原原始的嵌套层级。

### 6.2.4 着丝粒特异反转录转座子与着丝粒功能的协同演化

在染色体的核心区域**着丝粒**（centromere），转座子与宿主之间的关系已超出简单的寄生与镇压，演化出高度特化、接近共生的协同演化格局。在高等植物中，功能着丝粒由着丝粒特异组蛋白H3变体**CENH3**（相当于动物的CENP-A）的沉积所定义，负责在细胞分裂时组装动粒（kinetochore）并牵引纺锤丝。着丝粒区曾长期被称为基因组暗物质。由于其中充斥着极其冗长的串联卫星重复序列（satellite repeats，单体长度常在150至180 bp左右，如玉米中的*CentC*、水稻中的*CentO*、拟南芥中的*CEN178*），传统短读长测序技术无法将其拼接组装。近年来端粒到端粒（T2T）超长读长基因组组装技术的突破揭示了植物着丝粒的真实内部构造：它由大规模串联卫星重复序列与着丝粒特异LTR反转录转座子紧密交错构成，后者主要为*Ty3/Gypsy*超家族中的*CRM*亚谱系（即Centromeric Retrotransposon of Maize及其在各类植物中的同源元件）[待确认]。

*CRM*类反转录转座子与植物着丝粒及卫星重复序列之间展现出三方面的协同演化特征。首先是精确的着丝粒靶向整合。*CRM*元件的整合酶C端演化出了特化的色质结构域（CR motif），能够特异性识别富含CENH3的着丝粒核小体（或其特有的染色质微环境）。凭借这一机制，*CRM*元件在转座时几乎百分之百插入功能着丝粒核心区，将自身直接嵌入卫星重复序列阵列之中[待确认]。

其次是参与CENH3核小体结合与动粒微环境维持。染色质免疫共沉淀测序（CENH3 ChIP-seq）证实，植物着丝粒区的CENH3核小体不仅结合在卫星重复序列上，同样高密度地直接结合在*CRM*反转录转座子序列上。这类元件并未完全丧失转录活性。尽管着丝粒整体属于高度压缩的异染色质，穿插其中的*CRM*元件常维持低水平的转录活性，其产生的着丝粒非编码RNA被认为能够结合CENH3及着丝粒蛋白复合体，协助稳定动粒组装与着丝粒表观遗传身份的跨代维持[待确认]。

第三是推动着丝粒卫星序列的演化。着丝粒区域在减数分裂中重组受严格抑制，却属于全基因组演化速率最快的区域之一；在着丝粒驱动作用下，不同近缘物种甚至同一物种的不同染色体之间，着丝粒卫星序列的组成和长度都在剧烈更迭。*CRM*转座子的周期性高频插入，一方面直接打破原有单调的卫星重复阵列，通过不等同源重组和断裂修复诱发卫星DNA的扩张、收缩与同质化；另一方面，部分新生的着丝粒卫星单体甚至直接起源于退化*CRM*转座子内部片段的串联扩增。在拟南芥、玉米、水稻以及近年完成的葡萄T2T基因组组装中，均已清晰观察到年轻*CRM*/*Athila*类*Gypsy*元件在着丝粒核心区与卫星阵列的动态更替[待确认]。

## 6.3 结构变异、基因捕获与功能外适应（Exaptation）

### 6.3.1 高相似度转座子介导的异位重组与染色体结构变异

在真核生物基因组演化中，转座子不仅通过自身插入与切离改变局部DNA序列，也是引发宏观**染色体结构变异**（structural variations，SVs）的重要因素。其底层分子机制是**异位重组**（ectopic recombination），在细胞遗传学中也被称为**非等位同源重组**（non-allelic homologous recombination，NAHR）。正常的减数分裂同源重组发生在同源染色体上位置严格对应的等位区段之间，确保遗传物质精确交换而不改变基因组宏观结构。但同源重组机器只识别序列相似度。真核生物细胞内的DNA同源重组修复系统（如RAD51介导的链入侵系统）在寻找同源修复模板时，仅依据DNA序列相似度，而不核对染色体物理坐标。当基因组中某个近期爆发的转座子家族（尤其是长度达数kb至十数kb、序列一致性高达95%以上的年轻LTR反转录转座子或大型DNA转座子）在染色体不同位置散布了成百上千个高相似度拷贝时，这些散在分布的非等位拷贝极易在DNA双链断裂修复或减数分裂联会过程中发生错配并启动同源交换[待确认]。

依据发生错配的两个高相似度转座子拷贝的相对空间位置与方向，异位重组会衍生出四大类经典的染色体结构变异。同向排列拷贝错配会产生缺失与重复。当位于同一条染色体（或姐妹染色单体、同源染色体）不同位置的两个高度相似转座子拷贝呈同向排列（direct repeats）时，二者之间发生不等交叉互换，会使一条重组产物染色体把两个转座子之间的整个基因组区段（可能包含数十个甚至上百个蛋白质编码基因）彻底切除丢失，形成大片段缺失（deletion）；另一条互补的重组产物染色体则会同时获得该区段的双份拷贝，形成大片段串联重复（duplication）。前文所述的solo-LTR形成，实质上就是同一条LTR转座子内部两个同向LTR之间发生微型异位重组引发的内部缺失。

反向排列拷贝配对则会引发染色体倒位。当位于同一条染色体不同位置的两个高度相似转座子拷贝呈反向排列（inverted repeats）时，同一条DNA双链发生折返并使两个反向拷贝配对重组，将二者之间的整个染色体区段首尾翻转180度，形成染色体倒位（inversion）。由于倒位杂合体在减数分裂时倒位环内部的重组受到强烈抑制，由转座子介导的大型染色体倒位常将多个协同适应的基因锁定在一起，形成超级基因（supergene），推动生态型分化与生殖隔离的建立[待确认]。

非同源染色体错配则导致染色体易位。当两个高度相似的转座子拷贝分别位于两条不同的非同源染色体上时，它们之间的异位重组会导致两条非同源染色体交换各自的末端臂段，形成相互易位（reciprocal translocation）。染色体易位（translocation）会明显改变物种的核型（karyotype），并在杂合状态下导致减数分裂联会异常与配子半不育，是植物物种形成中染色体核型演化的重要动力。

大片段缺失和易位对宿主往往致命。这从另一个维度解释了宿主细胞为何必须对高拷贝转座子维持极高水平的DNA甲基化和H3K9me2异染色质压缩：异染色质除抑制转座子转录外，还强烈阻挡同源重组机器进入，在物理上遏制了高相似度转座子之间发生灾难性异位重组的频率。在玉米、水稻、小麦以及高度杂合的葡萄单倍型基因组等泛基因组比较研究中，研究者发现大量品种间或单倍型间的Mb级大片段倒位以及存在/缺失变异（PAV）的断点两侧，分布着成对的高相似度LTR反转录转座子或DNA转座子，为转座子驱动染色体结构重排提供了直接的基因组学证据[待确认]。

### 6.3.2 Pack-MULE与Helitron介导的外显子洗牌与嵌合新基因起源

部分Ⅱ类转座子能直接重排基因片段。除通过异位重组重塑染色体宏观骨架外，这类DNA转座子可在微观基因尺度上捕获、拼接并扩增宿主蛋白质编码基因的片段，驱动**外显子洗牌**（exon shuffling）与**嵌合新基因**（chimeric new genes）的起源。在高等植物中，这一现象的两大主角分别是第4.1.2节提及的**Pack-MULE**（*Mutator*样元件）与第4.3.2节详述的**Helitron**。

**Pack-MULE**是一类携带宿主基因组片段的非自主型*Mutator*超家族DNA转座子，两端保留了*Mutator*典型的长末端反向重复序列（TIR）和约9 bp的TSD，内部原本编码转座酶的区域则被来自宿主不同染色体的一个或多个基因片段所取代。水稻基因组中这类元件数量庞大。2004年，Jiang等人在水稻（*Oryza sativa*）基因组中系统鉴定出超过3000个Pack-MULE元件，捕获了超过1000个宿主基因的片段，其中相当一部分Pack-MULE内部同时串联了来自两个甚至多个完全不同宿主基因的外显子片段[待确认]。Pack-MULE捕获宿主基因片段的机制普遍认为与DNA双链断裂的间隙修复（gap repair）有关：当*Mutator*元件切离后，宿主修复系统在以非同源模板填补断裂口时，偶然将其他基因的DNA片段复制并拼接到了TIR之间，随后该嵌合元件被自主型*MuDR*转座酶反式动员并在基因组中扩增。与Helitron通过滚环复制3'端通读捕获基因片段不同，Pack-MULE对富含GC碱基的宿主基因片段表现出明显偏好，且在水稻等禾本科植物中尤为活跃[待确认]。

面对水稻Pack-MULE和玉米Helitron中数以千计的嵌合基因结构，演化基因组学界曾长期争论：它们究竟是植物新基因的主要来源，还是绝大多数注定消亡的基因组碎片？要作出严谨判断，必须建立清晰标准，严格区分真正的功能新基因（functional new genes）与无功能的假基因片段（pseudogene fragments）。区分二者需要多维度证据。首先是序列演化特征与纯化选择检验（$K_a/K_s$）。如果一个被转座子捕获的嵌合片段沦为假基因，插入后将不再受自然选择约束，非同义替代率（$K_a$）与同义替代率（$K_s$）的比值趋近于1（中性演化），并迅速积累移码突变和提前终止密码子。相反，如果该嵌合拷贝获得了真正的蛋白质编码功能，其编码区在近缘物种或群体演化中会承受显著纯化选择（$K_a/K_s < 1$），且阅读框保持完整。大规模演化分析表明，在水稻Pack-MULE和玉米Helitron捕获的数千个基因片段中，绝大多数（通常超过90%至95%）呈现中性退化特征，属于典型假基因；仅有极小比例（约数个百分点）显示出显著的纯化选择信号与完整嵌合开放阅读框，为植物基因组贡献了新的蛋白质结构域组合[待确认]。

其次是转录、翻译与蛋白质组学证据。常规RNA-seq检测到转座子内部有转录本读长，远不足以证明它是功能编码基因，因为许多沉默边缘的转座子或读穿转录都会产生无意义的转录噪音。真正的嵌合新基因需要结合全长转录组（验证剪接位点的精确性）、核糖体印迹测序（Ribo-seq，验证其确实结合核糖体进行翻译）以及质谱蛋白质组学数据（直接检测到嵌合肽段的存在）加以确证。

部分沦为假基因的元件仍有调控功能。近年研究发现，一部分虽然丧失蛋白质编码能力、沦为假基因的Pack-MULE，经由非编码路径获得了生物学功能：当这些包含宿主基因片段的Pack-MULE以反向或双向转录产生双链RNA时，它们能够生成靶向原宿主母本基因的小干扰RNA（siRNA），反过来在转录后水平负向微调原母本基因的表达量[待确认]。

### 6.3.3 转座子外适应（Exaptation）与驯化：从转座酶到宿主调控网络

当一个原本纯粹为了自身复制而存在的自私转座子（或其编码的蛋白质、顺式调控序列），在演化过程中被宿主征用并改造为执行全新宿主生理功能的基因组元件时，演化生物学将其称为**外适应**（exaptation）。这一概念由Stephen Jay Gould与Elisabeth Vrba于1982年提出，用于指代那些最初并非为当前功能而演化、但后来被自然选择挪作新用的生物性状[待确认]。在分子生物学与转座子研究中，针对转座子编码蛋白被宿主改造为新基因的过程，学界也常使用**分子驯化**（molecular domestication）这一同义术语。高等植物的外适应主要有两条路径。一条路径是蛋白质编码区的分子驯化，另一条路径是非编码顺式调控元件的外适应。

第一条路径是转座酶演变为转录因子。转座子编码的转座酶天然具备两项生化特性，一是特异性结合特定DNA序列基序的能力，二是与其他蛋白形成二聚体或复合物的能力。这两项特性与真核生物的转录因子（transcription factors）高度重合。因此，在演化史上多次发生过转座子丧失末端TIR和转座移动能力、但其转座酶基因被宿主保留并改造为全新宿主核心转录因子的驯化事件。

被子植物中最著名的转座酶驯化案例，是分布广泛的*FHY3*（*FAR-RED ELONGATED HYPOCOTYL 3*）与*FAR1*（*FAR-RED-IMPAIRED RESPONSE 1*）基因家族[待确认]。2007年，Lin等人证实，拟南芥中调控光敏色素A（phyA）远红光信号转导通路的核心转录因子FHY3和FAR1，直接起源于古老的*Mutator*样DNA转座子（MULE）的转座酶[待确认]。该转座酶在演化中丧失了移动能力。但其N端的C2H2型锌指DNA结合域被保留下来，专门识别宿主基因启动子上的特定顺式元件（FBS基序，`CACGCGC`），直接激活下游光信号基因（如*FHY1*和*FHL*）的转录。后续研究表明，FHY3/FAR1家族在被子植物中不仅主导幼苗去黄化与避荫反应，还整合进了生物钟节律、叶绿素合成、开花时间调控、淀粉代谢及逆境响应等核心生命过程[待确认]。另一个经典植物案例是拟南芥中的*DAYSLEEPER*基因，它起源于*hAT*超家族转座酶的驯化，结合特定基因启动子的Kubox1基序，是拟南芥正常胚胎发育与器官建成所必需的，敲除该基因会导致植株严重矮化甚至致死[待确认]。

第二条路径是LTR片段与MITEs演化为宿主基因的新启动子、增强子并推动调控网络重塑。与蛋白质驯化相比，转座子非编码序列作为顺式调控元件（*cis*-regulatory elements）的外适应在基因组中发生得更为频繁。如第3章和第5章所述，LTR反转录转座子的5'-LTR（尤其是U3区）天生包含一套功能完备的RNA聚合酶Ⅱ启动子、转录起始位点，以及响应高温、低温、干旱或激素信号的转录因子结合基序。当一个LTR转座子（或solo-LTR、MITE）偶然插入某个宿主蛋白质编码基因的上游时，就相当于直接给该基因送入一个现成的调控模块。这类插入发挥作用的方式不止一种。它既可以替代原有启动子，成为该基因的新替代启动子（alternative promoter），赋予基因全新的组织特异性或胁迫诱导表达模式；也可以在较远距离充当远程增强子（enhancer）或染色质绝缘子（insulator），精细调节邻近基因的转录强度。在系统生物学层面，如果同一个携带特定转录因子结合基序的转座子家族在一次爆发中先后插入数十个原本互不相关的宿主基因附近，就能将这批基因串联进同一个转录调控网络之中，实现调控网络重塑（regulatory network rewiring）。这一机制在哺乳动物胎盘发育基因网络和人类先天免疫干扰素响应网络中已有深入报道，在植物（如十字花科和禾本科）的胁迫响应与发育调控网络演化中也陆续出现新的候选案例[待确认]。

### 6.3.4 证明转座子外适应的严格证据链与常见过度解读陷阱

随着基因组测序、染色质可及性测序（ATAC-seq）和转录因子ChIP-seq成本大幅下降，近年来文献中声称某转座子家族驱动了植物适应性演化或某LTR片段是功能增强子的报道迅速增多。这类推断极易失之轻率。正如第1.2.3节剖析ENCODE争议时所强调的，转座子外适应研究很容易滑向事后适应主义叙事（adaptationist storytelling）。研究者在阅读文献和设计自身课题时，必须避开三类常见陷阱。

第一类是偶然共定位陷阱（co-localization fallacy）。在转座子占比高达40%至85%的植物基因组（包括葡萄、玉米、小麦）中，几乎每一个蛋白质编码基因的上游2 kb至5 kb范围内都能找到至少一个转座子碎片或MITE；仅因某个胁迫响应基因上游恰好存在转座子，就宣称它赋予了该基因胁迫响应能力，在统计学上缺乏说服力。第二类是将生化活性等同于适应性功能。在ATAC-seq中检测到某个转座子拷贝处于开放染色质状态，在ChIP-seq中检测到转录因子结合其上，甚至在RNA-seq中看到它与邻近基因同步上调，都只属于因果角色层面的生化信号；这些信号完全可能是转座子自身残留的自私转录活性，或是邻近活跃基因开放染色质环境带来的副产物，未必对宿主适应度有任何贡献。第三类是以单物种快照误判演化驱动力。仅凭单一参考基因组上的静态注释，无法判断该转座子插入是古老的保守功能元件，还是近期中性漂变偶然固定下来的普通多态性插入。

要在学术界严谨地确立一个转座子拷贝（尤其是顺式调控元件）发生了真正的功能外适应，必须构建完整的四重证据链。第一重是演化保守性与纯化选择证据。真正的宿主功能元件必然受到纯化选择的保护。对于蛋白质驯化基因（如*FHY3*/*FAR1*），需证明其在多个分化物种间保持直系同源共线性、丧失移动能力且 $K_a/K_s \ll 1$；对于顺式调控外适应，则需通过跨物种比较基因组学证明该特定位置的转座子片段（尤其是其核心转录因子结合基序）在演化上显著比周围中性DNA或其他非功能同源转座子拷贝更为保守，且在多个近缘物种的同源基因座中被稳定保留。

第二重是分子生化机制证据。研究者需要证明该转座子序列本身直接承载了调控活性，例如通过双荧光素酶报告基因实验（luciferase assay）、电泳迁移率变动分析（EMSA）或酵母单杂交实验，直接证实特定的宿主转录因子结合在该转座子内部的精确基序上并驱动转录。

第三重是因果遗传扰动证据。这是区分相关与因果的决定性环节。必须利用基因编辑技术（如CRISPR-Cas9精准敲除该特定转座子拷贝或其内部的核心顺式基序），在原位基因组背景下验证移除该转座子后，目标宿主基因的表达模式（如胁迫诱导性或组织特异性）是否发生可重复的显著丧失，并进而引发明确的植株表型改变。

第四重是群体遗传学与生态适应度证据。在群体水平上，结合多材料重测序数据，检验该转座子插入位点是否伴随显著的选择清除（selective sweep）信号、与特定环境因子（如温度、降水、海拔）或驯化性状是否呈现强关联，并在田间或受控逆境条件下评估携带与不携带该插入的近等基因系之间的实际适应度差异。

基础理论篇（第1至6章）至此结束。下一章起进入方法与实践篇，介绍如何在真实基因组数据中利用生物信息学算法检测、注释和分析转座子。

## 本章参考文献

---

## 补充图（开放来源与机制示意）

![F ch06 ltr age solo ltr](../figures/external_20261224/F_ch06_ltr_age_solo_ltr.png)

***图 6.3 | 完整 LTR 反转录转座子插入年龄估算原理（$T = K / 2\mu$）与 solo-LTR 形成机制。** **a**，完整 LTR 插入年龄分子钟：（1）反转录整合瞬间（$T = 0$），5'-LTR 与 3'-LTR 序列 100% 相同（序列分歧度 $K = 0$），两端为匹配的 TSD；（2）随演化时间推移（$T > 0$），两端 LTR 各自以中性替换速率 $\mu$（每碱基每年）独立积累点突变（红线标记），总分歧速率为 $2\mu$；（3）根据两翼 LTR 的序列分歧度 $K$ 按公式 $T = K / (2\mu)$ 估算插入时间，右下方线性曲线斜率为 $2\mu$（基因转换会抹平差异并导致估算年龄偏小）。**b**，元件内不等同源重组产生 solo-LTR 的三步过程：（1）完整 LTR 元件弯曲成环，使两端同向重复的 5'-LTR 与 3'-LTR 平行配对；（2）两条 LTR 之间发生同源重组交换（红色交叉 X）；（3）重组解析产生两个产物——染色体原位保留单个嵌合的 solo-LTR 且两端仍带原始相同的 4–6 bp TSD（导致基因组净收缩），被切离的内部 `gag-pol` 区与一条 LTR 形成染色体外环状 DNA 并在后续细胞分裂中丢失。数据来源：基于第 6 章（6.1.1–6.1.2 节）LTR 年代估算与基因组收缩机制绘制的概念示意图。*
来源：Original mechanism schematic created for TE-Lib；许可：CC BY 4.0。

![SCH ch06 ectopic recombination inversion](../figures/external_20261224/SCH_ch06_ectopic_recombination_inversion.png)

*SCH_ch06_ectopic_recombination_inversion.png（Robin Aasegg Araya; William B. Reinar; Ole K. Tørresen; Clément Goubert; Tara J. Daughton; Siv Nam Khang Hoff; Helle Tessand Baalsrud; Marine Servane Ono Brieuc; Anna Zofia Komisarczuk; Sissel Jentoft; José Cerca; Kjetill S. Jakobsen; Tatiana Giraud (2025). Chromosomal Inversions Mediated by Tandem Insertions of Transposable Elements. [Aasegg Araya et al., Genome Biology and Evolution 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12368964/). doi:10.1093/gbe/evaf131；PMC12368964 (Fig. 1)，CC BY 4.0）。*
来源：Robin Aasegg Araya; William B. Reinar; Ole K. Tørresen; Clément Goubert; Tara J. Daughton; Siv Nam Khang Hoff; Helle Tessand Baalsrud; Marine Servane Ono Brieuc; Anna Zofia Komisarczuk; Sissel Jentoft; José Cerca; Kjetill S. Jakobsen; Tatiana Giraud (2025). Chromosomal Inversions Mediated by Tandem Insertions of Transposable Elements. [Aasegg Araya et al., Genome Biology and Evolution 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12368964/). doi:10.1093/gbe/evaf131；PMC12368964 (Fig. 1)；链接：[https://doi.org/10.1093/gbe/evaf131](https://doi.org/10.1093/gbe/evaf131)；许可：CC BY 4.0。

![SCH ch06 gene capture transduction transduplication v2 full](../figures/external_20261224/SCH_ch06_gene_capture_transduction_transduplication_v2_full.png)

*SCH_ch06_gene_capture_transduction_transduplication_v2_full.png（Cerda-Hernandez & Bureau (2026), Genome Biology, doi:10.1186/s13059-026-04054-6, PMC13317346, Fig. 1 (complete Panel A-C)，CC BY 4.0）。*
来源：Cerda-Hernandez & Bureau (2026), Genome Biology, doi:10.1186/s13059-026-04054-6, PMC13317346, Fig. 1 (complete Panel A-C)；链接：[https://doi.org/10.1186/s13059-026-04054-6](https://doi.org/10.1186/s13059-026-04054-6)；许可：CC BY 4.0。

![SCH ch06 nested ltr insertions](../figures/external_20261224/SCH_ch06_nested_ltr_insertions.png)

*SCH_ch06_nested_ltr_insertions.png（Fan-Chun Zeng; You-Jie Zhao; Que-Jie Zhang; Li-Zhi Gao (2017). LTRtype, an Efficient Tool to Characterize Structurally Complex LTR Retrotransposons and Nested Insertions on Genomes. [Zeng et al., Frontiers in Plant Science 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5379124/). doi:10.3389/fpls.2017.00402；PMC5379124 (FIGURE 2)，CC BY（原文许可文字未写版本号））。*
来源：Fan-Chun Zeng; You-Jie Zhao; Que-Jie Zhang; Li-Zhi Gao (2017). LTRtype, an Efficient Tool to Characterize Structurally Complex LTR Retrotransposons and Nested Insertions on Genomes. [Zeng et al., Frontiers in Plant Science 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5379124/). doi:10.3389/fpls.2017.00402；PMC5379124 (FIGURE 2)；链接：[https://doi.org/10.3389/fpls.2017.00402](https://doi.org/10.3389/fpls.2017.00402)；许可：CC BY（原文许可文字未写版本号）。

![SCH ch06 rag transib domestication](../figures/external_20261224/SCH_ch06_rag_transib_domestication.png)

*SCH_ch06_rag_transib_domestication.png（Iryna Yakovenko; Jacob Agronin; L. Courtney Smith; Matan Oren (2021). Guardian of the Genome: An Alternative RAG/Transib Co-Evolution Hypothesis for the Origin of V(D)J Recombination. [Yakovenko et al., Frontiers in Immunology 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8355894/). doi:10.3389/fimmu.2021.709165；PMC8355894 (Figure 3)，CC BY 4.0）。*
来源：Iryna Yakovenko; Jacob Agronin; L. Courtney Smith; Matan Oren (2021). Guardian of the Genome: An Alternative RAG/Transib Co-Evolution Hypothesis for the Origin of V(D)J Recombination. [Yakovenko et al., Frontiers in Immunology 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8355894/). doi:10.3389/fimmu.2021.709165；PMC8355894 (Figure 3)；链接：[https://doi.org/10.3389/fimmu.2021.709165](https://doi.org/10.3389/fimmu.2021.709165)；许可：CC BY 4.0。

![SCH ch06 te chromosomal niche retention](../figures/external_20261224/SCH_ch06_te_chromosomal_niche_retention.png)

*SCH_ch06_te_chromosomal_niche_retention.png（E. Kejnovsky; P. Jedlicka; M. Lexa; Z. Kubat (2025). Factors determining chromosomal localization of transposable elements in plants. [Kejnovsky et al., Plant Biology 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12477314/). doi:10.1111/plb.70057；PMC12477314 (Fig. 2)，CC BY 4.0）。*
来源：E. Kejnovsky; P. Jedlicka; M. Lexa; Z. Kubat (2025). Factors determining chromosomal localization of transposable elements in plants. [Kejnovsky et al., Plant Biology 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12477314/). doi:10.1111/plb.70057；PMC12477314 (Fig. 2)；链接：[https://doi.org/10.1111/plb.70057](https://doi.org/10.1111/plb.70057)；许可：CC BY 4.0。

![SCH ch06 te exaptation stages](../figures/external_20261224/SCH_ch06_te_exaptation_stages.png)

*SCH_ch06_te_exaptation_stages.png（Melody Nicolau; Nathalie Picault; Guillaume Moissiard (2021). The Evolutionary Volte-Face of Transposable Elements: From Harmful Jumping Genes to Major Drivers of Genetic Innovation. [Nicolau et al., Cells 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8616336/). doi:10.3390/cells10112952；PMC8616336 (Figure 2)，CC BY 4.0）。*
来源：Melody Nicolau; Nathalie Picault; Guillaume Moissiard (2021). The Evolutionary Volte-Face of Transposable Elements: From Harmful Jumping Genes to Major Drivers of Genetic Innovation. [Nicolau et al., Cells 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8616336/). doi:10.3390/cells10112952；PMC8616336 (Figure 2)；链接：[https://doi.org/10.3390/cells10112952](https://doi.org/10.3390/cells10112952)；许可：CC BY 4.0。

![OA ch06 lai 2018 fig3 lai by sequencing technique](../figures/external_20261224/OA_ch06_lai_2018_fig3_lai_by_sequencing_technique.png)

*统计图（箱线图）。Figure 3 from Ou et al., Nucleic Acids Res 2018. https://doi.org/10.1093/nar/gky730. CC BY 4.0.*
来源：Ou S, Chen J, Jiang N. Nucleic Acids Res 2018. DOI: https://doi.org/10.1093/nar/gky730 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC6265445/ (Figure 3。原图注开头：Comparison of LAI scores among genomes sequenced using different techniques.)；许可：CC BY 4.0。

![OA ch06 lai 2018 fig4 regional lai rice maize](../figures/external_20261224/OA_ch06_lai_2018_fig4_regional_lai_rice_maize.png)

*统计图（区域 LAI）。Figure 4 from Ou et al., Nucleic Acids Res 2018. https://doi.org/10.1093/nar/gky730. CC BY 4.0.*
来源：Ou S, Chen J, Jiang N. Nucleic Acids Res 2018. DOI: https://doi.org/10.1093/nar/gky730 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC6265445/ (Figure 4。原图注开头：LAI score reveals regional assembly quality of repetitive sequences.)；许可：CC BY 4.0。

![OA ch06 lai 2018 fig5 lai rice arabidopsis maize assemblies](../figures/external_20261224/OA_ch06_lai_2018_fig5_lai_rice_arabidopsis_maize_assemblies.png)

*统计图（各版本基因组 LAI）。Figure 5 from Ou et al., Nucleic Acids Res 2018. https://doi.org/10.1093/nar/gky730. CC BY 4.0.*
来源：Ou S, Chen J, Jiang N. Nucleic Acids Res 2018. DOI: https://doi.org/10.1093/nar/gky730 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC6265445/ (Figure 5。原图注开头：LTR Assembly Index of model plant genomes.)；许可：CC BY 4.0。

![OA ch06 panrepet 2026 fig6 shared insertion age](../figures/external_20261224/OA_ch06_panrepet_2026_fig6_shared_insertion_age.png)

*共享 TE 插入年龄分布（Saidi et al., Genome Biol 2026, 10.1186/s13059-026-03984-5, PMC13059284 (Fig. 6)）。*
来源：Saidi et al., Genome Biol 2026, 10.1186/s13059-026-03984-5, PMC13059284 (Fig. 6)；链接：[https://doi.org/10.1186/s13059-026-03984-5](https://doi.org/10.1186/s13059-026-03984-5)；许可：CC BY 4.0。

![OA ch06 plantlai 2023 fig4 lai ltr content solanaceae poaceae fabaceae](../figures/external_20261224/OA_ch06_plantlai_2023_fig4_lai_ltr_content_solanaceae_poaceae_fabaceae.png)

*统计图（LAI 与 LTR 含量）。Figure 4 from Mokhtar et al., AoB Plants 2023. https://doi.org/10.1093/aobpla/plad015. CC BY 4.0.*
来源：Mokhtar MM, Abd-Elhalim HM, El Allali A. AoB Plants 2023. DOI: https://doi.org/10.1093/aobpla/plad015 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC10184434/ (Figure 4。原图注开头：LAI value, percentage of total LTR and percentage of intact LTR-RT of Solanaceae, Poaceae and Fabaceae assembled genomes.)；许可：CC BY 4.0。

![OA ch06 printe 2026 fig3 TE genome size simulation](../figures/external_20261224/OA_ch06_printe_2026_fig3_TE_genome_size_simulation.png)

*模拟结果。Fig. 3 from Benson et al., Nat Commun 2026. https://doi.org/10.1038/s41467-026-78884-0. CC BY 4.0.*
来源：Benson CW, Chen TH, Thomson SJ, Deng CH, Ou S. Nat Commun 2026. DOI: https://doi.org/10.1038/s41467-026-78884-0 ；PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC13728204/ (Fig. 3。原图注开头：Modeling TEs' contribution to genome size evolution using fixed (a-f) and variable (g-j) rate methods.)；许可：CC BY 4.0。

![P ch06 barley ears two six row](../figures/external_20261224/P_ch06_barley_ears_two_six_row.jpg)

*二棱（左）和六棱（右）大麦穗。图片：Xianmin Chang，Public domain，来自 Wikimedia Commons。*
来源：[File:BarleyEars.JPG](https://commons.wikimedia.org/wiki/File:BarleyEars.JPG)；许可：Public domain。

![P ch06 bread wheat ears cc0](../figures/external_20261224/P_ch06_bread_wheat_ears_cc0.jpg)

*田间的普通小麦穗。图片：Bright estrellas，CC0 1.0，来自 Wikimedia Commons。*
来源：[File:"Колосок"-"Пшеница".jpg](https://commons.wikimedia.org/wiki/File:%22%D0%9A%D0%BE%D0%BB%D0%BE%D1%81%D0%BE%D0%BA%22-%22%D0%9F%D1%88%D0%B5%D0%BD%D0%B8%D1%86%D0%B0%22.jpg)；许可：CC0 1.0。

![P ch06 maize plants](../figures/external_20261224/P_ch06_maize_plants.jpg)

*田间生长的玉米植株。图片：Hopeoflight，CC0，来自 Wikimedia Commons。*
来源：[File:Maize plants Singair.jpg](https://commons.wikimedia.org/wiki/File:Maize_plants_Singair.jpg)；许可：CC0。

![P ch06 sorghum field cc0](../figures/external_20261224/P_ch06_sorghum_field_cc0.jpg)

*高粱田，前景是结穗的高粱植株。图片：Sciencia58，CC0 1.0，来自 Wikimedia Commons。*
来源：[File:Hirsefeld - Sorghum bicolor 1.jpg](https://commons.wikimedia.org/wiki/File:Hirsefeld_-_Sorghum_bicolor_1.jpg)；许可：CC0 1.0。

