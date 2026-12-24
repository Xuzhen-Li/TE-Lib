# 第5章 宿主沉默机制与表观遗传调控

![图 5.1 植物转座子的经典 RdDM 沉默通路与异染色质维持机制。](../figures_v4/F_ch05_rddm_silencing.png)

**图 5.1 | 植物转座子的经典 RdDM 沉默通路与异染色质维持机制。** **a**，经典 RNA 导向的 DNA 甲基化（RdDM）通路建立从头（*de novo*）甲基化的六步级联过程：（1）Pol IV 以靶转座子位点为模板转录单链 RNA（ssRNA）；（2）RDR2 合成双链 RNA（dsRNA）；（3）DCL3 将 dsRNA 切割为 24-nt siRNA；（4）AGO4 装载 24-nt siRNA 形成效应复合物；（5）Pol V 在靶转座子位点转录新生支架 RNA（scaffold RNA），AGO4–siRNA 复合物与其碱基配对；（6）招募甲基转移酶 DRM2，在 CG、CHG 和 CHH 三种序列背景下催化从头 DNA 甲基化。**b**，维护甲基化、异染色质锁定与表观边界调控：上方展示三种背景的维护机制——CG 甲基化由 MET1 维持；CHG 甲基化（CMT3）与组蛋白修饰 H3K9me2（由 SUVH4/5/6 即 KYP 催化）构成自强化正反馈循环；深层异染色质中的 CHH 甲基化由染色质重塑因子 DDM1 协同 CMT2 维持，共同将转座子锁定为致密、转录沉默的异染色质。下方展示主动 DNA 去甲基化酶（ROS1 / DME）在沉默转座子与邻近活跃宿主基因之间建立表观遗传边界，阻止甲基化顺式扩散（cis-spreading）抑制宿主基因。数据来源：基于第 5 章植物 DNA 甲基化与异染色质维持机制绘制的概念示意图。由 Nano Banana 生成。

## 5.1 植物DNA甲基化与RdDM（RNA导向的DNA甲基化）通路

### 5.1.1 植物DNA甲基化的三种序列背景与甲基转移酶分工

在真核生物基因组中，胞嘧啶第5位碳原子的甲基化（5-甲基胞嘧啶，5mC）是最稳定、研究最深入的表观遗传修饰之一。这是抑制转座子的第一道防线。高等植物缺乏适应性免疫系统，基因组中又分布着大量转座子，DNA甲基化由此承担起压制转座子转录与移动的主要任务。哺乳动物的DNA甲基化几乎局限于对称的CG二核苷酸，植物基因组中的DNA甲基化则广泛存在于三种序列背景（sequence contexts）中，即**CG**、**CHG**和**CHH**（H代表除鸟嘌呤G以外的任意碱基，即A、T或C）（doi:10.1038/nrg2719）。

这三种序列背景在双链DNA上的对称性差异，直接决定了它们在有丝分裂和减数分裂DNA复制过程中的维持方式。CG和CHG属于对称位点（symmetric sites）：双链DNA一条链上的`5'-CG-3'`或`5'-CHG-3'`，其互补链对应位置同样是`5'-CG-3'`或`5'-CHG-3'`。DNA半保留复制后，亲代旧链保留原有甲基化修饰，新合成子链尚未甲基化，形成半甲基化（hemimethylated）双链，细胞只需识别旧链模板，就能将甲基基团复制到新链对应胞嘧啶上，实现复制偶联维持。CHH的情况正好相反。它属于非对称位点（asymmetric site），互补链对应位置没有可供对称配对的胞嘧啶，DNA复制后新子链无法依据旧链模板直接拷贝，每次细胞分裂后都必须依赖专门的**从头甲基化（*de novo* methylation）**机制重新建立（doi:10.1038/nrg2719）。

高等植物演化出四类DNA甲基转移酶，分别负责上述三种序列背景的建立与维持。对称位点由MET1和CMT3分担。**MET1（METHYLTRANSFERASE 1）**负责维持CG位点甲基化，是哺乳动物DNMT1的植物直系同源蛋白；DNA复制叉推进时，SRA结构域蛋白VIM1/2/3（VARIANT IN METHYLATION，相当于哺乳动物UHRF1）识别半甲基化CG位点，再招募MET1修饰新合成子链上的胞嘧啶（doi:10.1038/nrg2719）。由于模板复制的保真度很高，CG甲基化在植物中表现出最强的跨代遗传稳定性。**CMT3（CHROMOMETHYLASE 3）**是植物特有的DNA甲基转移酶，负责维持CHG位点甲基化；其蛋白序列同时包含识别组蛋白修饰的色质结构域（chromodomain）和BAH结构域，不依赖半甲基化DNA模板，直接通过识别抑制性组蛋白修饰H3K9me2定位到异染色质区并催化CHG甲基化（详见5.2.1节）（doi:10.1038/nrg2719）。

**CMT2（CHROMOMETHYLASE 2）**主要维持致密异染色质区内部长片段转座子的CHH甲基化。早期研究曾以为植物全部CHH甲基化都由RdDM通路和DRM2催化，但后续全基因组甲基化组分析表明，在着丝粒及近着丝粒致密异染色质深处，CMT2同样借助识别H3K9me2，独立于小RNA通路催化绝大部分长片段转座子（尤其是大型*Gypsy*元件）内部的CHH甲基化[待确认]。**DRM2（DOMAINS REARRANGED METHYLTRANSFERASE 2）**负责CG、CHG和CHH三种序列背景的从头甲基化，并维持常染色质区短小转座子及长转座子边缘区域的CHH甲基化（doi:10.1038/nrg2719）。DRM2是哺乳动物DNMT3的植物同源物，其催化结构域在演化中发生过环状重排。DRM2的靶向机制与前两者不同。它自身无法识别特定DNA序列，必须依靠小干扰RNA（siRNA）制导的RdDM通路才能定位并沉默目标转座子。

在拟南芥、玉米、葡萄等绝大多数被子植物中，许多中等或高表达的管家蛋白质编码基因内部（主要是外显子区）带有显著的CG甲基化，即**基因体甲基化（gene body methylation，gbM）**，但几乎缺乏CHG和CHH甲基化。这种单纯的CG甲基化不抑制转录。沉默状态的转座子则截然不同，在CG、CHG和CHH三种序列背景上同时呈现重度甲基化。分析植物全基因组亚硫酸氢盐测序（WGBS）数据时，CHG和CHH甲基化是判断一个区域是否受到转座子异染色质沉默压制的直接标志。

### 5.1.2 经典RdDM通路的分子机器与级联过程

**RNA导向的DNA甲基化（RNA-directed DNA methylation，简称RdDM）**以RNA分子指导目标DNA位点的从头甲基化。这一过程依赖两类植物特有聚合酶。为了阻止转座子被常规RNA聚合酶Ⅱ（Pol II）转录，植物动用从Pol II演化而来的**RNA聚合酶IV（Pol IV）**与**RNA聚合酶V（Pol V）**，主动低水平转录转座子区域，借此合成制导小RNA和锚定支架RNA，最终将DRM2引导至目标转座子DNA上（doi:10.1038/nrg2719）。经典RdDM通路（canonical RdDM）在分子机制上分为上下游两个偶联分支。

上游分支负责24-nt siRNA的生物合成。Pol IV由12个亚基组成。其最大亚基NRPD1为植物特有，不识别常规基因启动子，由含SAWADEE结构域的蛋白**SHH1（SAWADEE HOMEODOMAIN HOMOLOG 1）**与染色质重塑因子**CLSY1–4（CLASSY）**家族协同招募至带有H3K9me2修饰且缺乏激活标记H3K4me的转座子位点[待确认]，随后转录出约30至45 nt的非编码单链RNA。与Pol IV紧密偶联的**RNA依赖性RNA聚合酶2（RDR2）**直接以该短单链RNA为模板合成互补链，生成双链RNA（dsRNA）（doi:10.1038/nrg2719）。短双链RNA随后被核内III型核糖核酸内切酶**DCL3（DICER-LIKE 3）**切割成长度为24个核苷酸（24-nt）的小干扰RNA（siRNA）双链；RNA甲基转移酶**HEN1**在24-nt siRNA的3'末端核糖2'-OH基团上添加甲基修饰，防止其被核酸外切酶降解或尿苷酸化。成熟的24-nt siRNA装载入效应蛋白**AGO4（ARGONAUTE 4）**（或功能冗余的AGO6/AGO9），弃去伴随链，保留单链引导RNA，组装成具备序列搜寻能力的RNA诱导转录沉默复合物（RITS-like complex）。

下游分支负责支架RNA转录及DNA甲基化执行。Pol V的最大亚基为NRPE1。Pol V由**DDR复合物**（DRD1染色质重塑因子、DMS3和RDM1组成）以及识别已存在DNA甲基化的SRA结构域蛋白**SUVH2和SUVH9**招募至目标转座子位点[待确认]，沿转座子DNA转录出较长的非编码RNA，称为**支架转录本（scaffold transcript）**，该转录本不脱离染色质，暂时锚定在Pol V复合体与目标DNA局部微环境中。装载24-nt siRNA的AGO4复合物进入靶位点后，一方面通过AGO4与NRPE1的C端GW/WG重复结构域直接发生蛋白-蛋白互作，另一方面通过24-nt siRNA与正在合成的支架转录本反向互补碱基配对；这种双重结合确保了靶向特异性，避免误伤宿主正常编码基因。随后，AGO4-siRNA-Pol V复合物招募**DRM2**，将其递送至支架RNA紧邻的宿主双链DNA上，在CG、CHG和CHH三种序列背景上催化胞嘧啶从头甲基化（doi:10.1038/nrg2719）。新建立的DNA甲基化进而促进H3K9me2沉积以及SUVH2/9对Pol V的继续招募，形成自我强化闭环。

### 5.1.3 非经典RdDM通路：新侵入与高活性转座子的初始沉默建立

经典RdDM通路存在上游启动悖论。虽然该通路擅长维持已有沉默，但Pol IV的招募依赖H3K9me2（由SHH1识别），Pol V的招募依赖已存在的DNA甲基化（由SUVH2/9识别）。当一个全新的、完全未甲基化的活跃转座子经远缘杂交、水平转移或胁迫激活首次进入植物基因组时，细胞内既没有针对它的H3K9me2，也没有既有DNA甲基化，宿主如何建立第一波**初始沉默（*de novo* initiation of silencing）**？

非经典RdDM通路解决了这一问题。过去十余年的分子遗传学研究表明，植物演化出多条**非经典RdDM通路（non-canonical RdDM）**，其中最具代表性的是**Pol II–RDR6依赖的21至22-nt siRNA通路**[待确认]。当逃脱沉默的新侵入或高活性转座子在细胞核内被常规Pol II大量转录后，转座子mRNA被运出细胞核。宿主的正常基因mRNA会顺利进入核糖体翻译，但活跃转座子转录本常因缺乏标准内含子、具有异常剪接结构、缺乏完整poly(A)尾，或受到特定miRNA（例如专门靶向LTR转座子保守PBS区或编码区的22-nt miRNA）切割，而被宿主细胞识别为异常RNA（aberrant RNA）[待确认]。

一旦被标记为异常RNA，这些转座子转录本便迅速被细胞质中的**RDR6（RNA-DEPENDENT RNA POLYMERASE 6）**和**SGS3**捕获，以单链mRNA为模板合成长双链RNA，再由**DCL2和DCL4**（不同于经典通路的DCL3）切割成长度为21-nt和22-nt的siRNA。这类小RNA同时发挥双重作用。大部分21至22-nt siRNA装载入AGO1，在细胞质中直接切割并降解剩余转座子mRNA，通过**转录后基因沉默（PTGS）**立刻阻断转座酶或逆转录酶翻译；另一部分装载入**AGO6**（或AGO4）并转运回细胞核，直接与该活跃转座子位点上尚未关闭的Pol II（或低水平Pol V）新生转录本配对，招募DRM2在原本裸露的转座子DNA上打下第一批从头甲基化标记，启动**转录水平从头甲基化（TGS）**[待确认]。

RDR6-DCL2/4介导的初始DNA甲基化一旦建立，便迅速吸引H3K9me2沉积，进而激活SHH1和SUVH2/9对Pol IV与Pol V的招募。初始沉默由此转入长期维持阶段。防御从非经典Pol II–RDR6（21至22-nt）通路交接至经典Pol IV–RDR2–DCL3（24-nt）RdDM通路，最终由MET1和CMT3接管并锁定为可跨代遗传的深度异染色质沉默。这套从PTGS向TGS的连续转换过程，已在拟南芥*Evadé*（*EVD*）*Copia*转座子爆发实验中得到实时观测与证实[待确认]。

### 5.1.4 转座子拷贝数阈值与宿主小RNA防御体系的动态平衡

非经典与经典RdDM的接力机制会产生**拷贝数阈值效应（copy-number threshold）**。这一效应已在拟南芥中得到验证。研究者通过在*ddm1*或*met1*突变体背景中解除表观沉默，释放单个活跃的*EVD*反转录转座子拷贝，再将其杂交回野生型背景追踪其命运。当*EVD*在基因组中的拷贝数极低（仅有1至数个拷贝）时，它能逃避彻底沉默，在连续多个世代保持低水平活跃并不断产生新插入；一旦*EVD*拷贝数累积突破临界阈值（拟南芥*EVD*实验中约为40个拷贝），宿主表观沉默系统便在几乎一个世代内全面激活，产生大量21至22-nt和24-nt siRNA，将全基因组中的所有*EVD*拷贝同步沉默[待确认]。

这一阈值背后是RNA代谢的动力学平衡。在低拷贝阶段，活跃转座子产生的Pol II转录本总量较少，尚未超过宿主常规RNA降解途径（如外切体exosome和5'→3'核酸外切酶XRN4）的清理上限，绝大多数转录本被直接降解，很少分流进入RDR6介导的双链RNA合成通路，因而出现转录本稀释效应，无法触发大规模siRNA扩增与从头甲基化。高拷贝阶段则会触发阈值效应。随着转座子拷贝数呈指数级攀升，全基因组转录本总量迅速使常规RNA质量控制机器饱和，溢出的异常RNA大量涌入RDR6–SGS3通路，触发链式反应般的次级siRNA级联扩增；大量21至22-nt和24-nt siRNA在细胞核内以反式作用（*in trans*）扫描整个基因组，无论新插入拷贝还是古老母本拷贝，只要序列高度同源，全部同步获得DNA甲基化标记并永久沉默。

这种动力学平衡解释了为什么植物基因组中极少出现单一转座子家族无限制扩张的极端情况，也解释了为何许多古老转座子家族在经历短暂爆发窗口期后，常停留在几百或几千个拷贝的规模上。无性繁殖植物也不例外。在葡萄这类多年生木本作物中，漫长的无性繁殖周期拉长了世代交替的时间尺度，但体细胞内持续运作的拷贝数监测与小RNA防御阈值，仍在限制转座子的过度扩张。

## 5.2 组蛋白修饰、染色质重塑与异染色质维持

### 5.2.1 H3K9me2与CHG甲基化的自强化正反馈循环

在真核生物细胞核内，DNA紧密缠绕在组蛋白（H2A、H2B、H3、H4）八聚体构成的核小体上，再进一步折叠压缩为染色质。转座子沉默需要组蛋白修饰协同。高等植物异染色质区最核心的抑制性组蛋白标记是**组蛋白H3第9位赖氨酸的二甲基化（H3K9me2）**（以及单甲基化H3K9me1和H3K27me1）[待确认]。植物细胞在H3K9me2与非CG DNA甲基化（尤其是CHG甲基化）之间构建了**自强化正反馈循环（self-reinforcing feedback loop）**，核心执行者是DNA甲基转移酶**CMT3**（及CMT2）与组蛋白H3K9甲基转移酶**SUVH4/5/6**（SUVH4即KYP，KRYPTONITE）（doi:10.1038/nrg2719）。

这一互锁环路由两个半环组成。在读DNA甲基化、写组蛋白修饰的半环中，SUVH4（KYP）、SUVH5和SUVH6的N端均带有特异的**SRA（SET- and RING-associated）结构域**，能够直接识别并结合DNA双链上已甲基化的CHG（以及CHH）胞嘧啶碱基，将该胞嘧啶从双螺旋中翻转嵌入结合口袋；定位完成后，SUVH4/5/6利用C端的**SET催化结构域**将甲基添加到紧邻核小体的组蛋白H3尾部第9位赖氨酸上，催化生成H3K9me2（doi:10.1038/nrg2719）。在读组蛋白修饰、写DNA甲基化的半环中，CMT3内部同时嵌入**BAH（bromo-adjacent homology）结构域**和**色质结构域（chromodomain）**；晶体结构解析证实，这两个结构域能以高亲和力特异性识别并结合核小体上的H3K9me2修饰尾巴[待确认]。锚定至核小体后，CMT3的甲基转移酶催化域顺势对缠绕在该核小体上的DNA双链CHG位点进行甲基化；同理，CMT2被H3K9me2招募后催化异染色质深处的CHH甲基化。

每次细胞有丝分裂进行DNA复制时，带有H3K9me2修饰的旧组蛋白随机分配到两条子代DNA上，旧DNA链同时保留CHG甲基化。双向读写循环很快就能补齐缺口。因复制稀释的CHG甲基化或H3K9me2在CMT3与SUVH4/5/6的协同作用下迅速恢复饱和，一旦转座子纳入该正反馈循环，即使上游RdDM小RNA信号完全消失，它仍能独立维持异染色质压缩与长期转录沉默。

### 5.2.2 染色质重塑因子DDM1的核心作用及其与RdDM的区室分工

1993年，Vongs等人在拟南芥中筛选DNA甲基化显著降低的突变体时，首次鉴定出*ddm1*突变体[待确认]。这一发现最初出乎学界意料。*DDM1*（*DECREASE IN DNA METHYLATION 1*）编码属于SWI2/SNF2超家族的**ATP依赖性染色质重塑因子（chromatin remodeler）**，并不属于DNA甲基转移酶。在*ddm1*功能丧失突变体中，拟南芥全基因组DNA甲基化总量骤降高达70%，着丝粒与近着丝粒异染色质剧烈去压缩，大量沉睡数百万年的LTR反转录转座子和DNA转座子苏醒并高频跳跃，植株在连续自交数代后积累严重的发育畸形和育性衰退[待确认]。

关键线索来自连接组蛋白H1。一个不直接催化甲基化反应的染色质重塑因子为何对转座子沉默具有决定性影响，这一问题在结合**连接组蛋白H1（linker histone H1）**的研究后得以阐明[待确认]。致密的着丝粒和近着丝粒异染色质区核小体紧密排列，并大量结合连接组蛋白H1；H1将核小体间的连接DNA紧束压缩为高阶染色质纤维，既阻挡RNA聚合酶Ⅱ进入，也妨碍DNA甲基转移酶（MET1、CMT3、CMT2）在DNA复制后接触核小体上的底物DNA。DDM1利用水解ATP释放的能量，滑动核小体并暂时驱逐或置换异染色质中的连接组蛋白H1，为MET1、CMT3和CMT2打开接触DNA的窗口，使其顺利完成甲基化维持[待确认]。

比较DDM1与RdDM突变体的全基因组甲基化组表明，两条通路并不冗余，各自负责不同生态位的转座子[待确认]。两者的分工具有明确的区室界限。位于着丝粒和近着丝粒深处的完整大型LTR反转录转座子（尤其是长度数kb至十数kb的*Gypsy*元件）包裹在富含H1的致密异染色质中，物理空间受限，Pol IV、Pol V等庞大的RdDM复合体难以渗透其内部，因此这些长片段转座子内部几乎完全依赖DDM1克服H1屏障，由MET1、CMT3和CMT2维持稳定的CG、CHG和CHH甲基化。相反，位于基因丰富常染色质臂上、紧邻蛋白质编码基因的短小转座子（如MITEs、SINEs、TRIMs和碎片化转座子），以及大型异染色质转座子与常染色质交界的末端边缘区，染色质结构相对疏松开放、H1富集度低；这些区域由RdDM主导，Pol IV和Pol V在此高度活跃，持续产生24-nt siRNA并引导DRM2维持高水平CHH甲基化，防止异染色质边界退缩或短小转座子意外激活。

这一分工澄清了一个常见误解。敲除RdDM通路（如*nrpd1*或*drm2*突变体）并不会导致植物基因组中所有转座子全面激活。在拟南芥*drm2*或*nrpd1*突变体中，绝大多数着丝粒异染色质区的大型转座子仍保持沉默，真正脱抑制的只是常染色质区的一部分短小或年轻转座子；唯有在*ddm1*或*met1*突变体（或*ddm1*与*rdr2*双突变体）中，全基因组范围的转座子爆发才会出现。在玉米、小麦或葡萄等转座子比例远高于拟南芥的大型植物基因组中，常染色质臂上交错分布着大量转座子与基因，RdDM通路在基因邻近区域的隔离作用十分关键，例如玉米中紧邻基因上下游的*mCHH islands*（CHH甲基化岛）[待确认]。

### 5.2.3 转座子沉默的“顺式扩散”效应及其对邻近基因的抑制

宿主利用DNA甲基化和H3K9me2包裹转座子，在遏制转座子跳跃的同时带来了附带损伤（collateral damage）。这种抑制常会波及邻近基因。由于CMT3与SUVH4/5/6构成的正反馈循环具有局部自催化扩张倾向，一旦转座子插入蛋白质编码基因的启动子区、增强子区、内含子甚至下游侧翼区域，覆盖在转座子上的DNA甲基化和H3K9me2修饰往往不会停留在转座子的物理边界内，常向两侧宿主非重复DNA序列蔓延，这一现象称为**异染色质沉默的顺式扩散（*cis*-spreading）**。

顺式扩散的范围在不同物种间存在显著差异。在基因组高度紧凑的拟南芥中，转座子甲基化的扩散距离通常较短，多在几百bp以内；在玉米、大麦、小麦以及葡萄等转座子丰度高、基因间区宽阔的作物基因组中，大型LTR反转录转座子引发的H3K9me2与DNA甲基化扩散有时能延伸至1 kb至数kb之外[待确认]。不同转座子的扩散能力也不一致。一般而言，长度越长、越年轻、拷贝数越高、且同时富集H3K9me2与高密度CHH/CHG甲基化的LTR反转录转座子，向邻近基因扩散异染色质的能力越强；短小的MITEs虽然自身常被高度甲基化，扩散范围却相对有限。

当转座子的异染色质标记顺式扩散并覆盖邻近宿主基因的启动子或核心转录调控区时，会导致该基因染色质压缩、转录因子无法结合，引起转录下调甚至彻底表观遗传沉默。这会显著增强纯化选择压力。群体遗传学研究表明，在拟南芥、水稻、玉米和葡萄等植物中，紧邻基因（尤其是必需基因和高表达基因）的高甲基化转座子，其群体等位基因频率显著低于基因间区远端转座子，承受着更强烈的纯化选择。基因附近转座子之所以有害，很多时候源于宿主表观沉默波及了邻近基因，未必是转座子序列本身破坏了编码框。

在极少数情况下，转座子插入基因附近并引发的甲基化扩散恰好产生受自然选择或人工驯化青睐的表型变异，从而塑造自然群体中的**表观等位基因（epialleles）**与表型多样性。例如，在甜瓜（*Cucumis melo*）性别决定中，名为*Gyno-hAT*的DNA转座子插入雌花发育抑制基因*CmWIP1*下游，其DNA甲基化顺式扩散至*CmWIP1*启动子区并引起该基因表观沉默，使甜瓜由雄花两性花同株转变为全雌株[待确认]。木本果树中也常见类似现象。在油棕、苹果和葡萄中，基因附近转座子的甲基化状态波动是驱动重要农艺性状表观变异的常见源头。

### 5.2.4 表观遗传边界的维持：主动DNA去甲基化酶（ROS1/DME）的制衡

许多高等植物基因组中，转座子占比高达40%至85%，并与数万个蛋白质编码基因交错分布。植物需要主动机制维持表观边界。为了在压制转座子与维持邻近基因正常表达之间划出清晰的表观遗传边界（epigenetic boundaries），植物演化出主动DNA去甲基化酶（active DNA demethylases）家族与组蛋白去甲基化酶（如IBM1）。与哺乳动物主要依赖TET双加氧酶氧化5mC不同，植物采用基于**碱基切除修复（base excision repair，BER）**途径的直接去甲基化系统，其核心酶是一类双功能DNA糖基化酶/裂解酶，在拟南芥中主要包括**ROS1（REPRESSOR OF SILENCING 1）**、**DME（DEMETER）**、**DML2**和**DML3**四个成员（doi:10.1038/nrg2719）。其中，ROS1在营养组织中广泛表达，是维持体细胞基因组表观边界的主力；DME特异性高表达于雌雄配子体的伴侣细胞（中央细胞和花粉营养核）中，主导生殖发育的表观重编程（详见5.3.3节）。

ROS1直接切除甲基化胞嘧啶。它识别并特异性结合异常甲基化的DNA区域，切断5-甲基胞嘧啶碱基与脱氧核糖之间的N-糖苷键，移除整个甲基化碱基并在磷酸二酯骨架上切开缺口；随后宿主的碱基切除修复系统（DNA聚合酶和连接酶）在此处填入新的未甲基化胞嘧啶，不依赖DNA复制即可完成主动去甲基化（doi:10.1038/nrg2719）。在全基因组尺度上，ROS1精准靶向蛋白质编码基因启动子与邻近转座子的交界地带，持续清除RdDM或CMT3越界扩散的甲基化修饰，阻断异染色质顺式扩散，维持邻近基因染色质开放和正常转录。在*ros1*功能丧失突变体中，成百上千个紧邻转座子的宿主基因启动子区出现显著DNA高甲基化，导致这些基因异常沉默。

植物还为ROS1建立了**表观遗传恒温器（epigenetic rheostat，简称MEMS：methylation monitoring sequence）**调控机制[待确认]。其调控逻辑与多数基因相反。*ROS1*基因启动子区紧邻处存在一个短小转座子片段，受RdDM甲基化调控，但*ROS1*启动子区的DNA甲基化并不抑制表达，反而会激活*ROS1*自身转录。当细胞内RdDM活性过高、全基因组甲基化偏高时，*ROS1*启动子区高度甲基化，促使细胞大量表达ROS1去甲基化酶以对抗过度甲基化；反之，当甲基化水平下降（如在*nrpd1*或*met1*突变体中），*ROS1*启动子区去甲基化，*ROS1*自身表达骤降，避免甲基化进一步流失[待确认]。

除ROS1介导的DNA边界防御外，植物还利用组蛋白H3K9去甲基化酶**IBM1（INCREASE IN BONSAI METHYLATION 1）**保护活跃转录的基因体免受异染色质入侵。IBM1含有JmjC去甲基化结构域。它专门在RNA聚合酶Ⅱ活跃转录的基因内部清除意外沉积的H3K9me2修饰。在*ibm1*突变体中，数千个原本仅带有CG基因体甲基化的活跃基因内部会异常积累H3K9me2，进而招募CMT3引发基因体CHG高甲基化，严重扰乱基因表达与发育[待确认]。

## 5.3 转座子的逃逸、胁迫激活与表观遗传重编程

### 5.3.1 打破转座子沉默的环境与生理诱因

转座子的表观沉默并非绝对静止。尽管高等植物拥有DNA甲基化、H3K9me2、DDM1以及经典与非经典RdDM通路，在剧烈环境波动或人工离体操作等生理条件下，表观遗传稳态仍会发生局部或全局松动，使原本沉睡的转座子短暂恢复转录，甚至完成新的转座插入。在已知的五类诱因中，**高温胁迫（heat stress）**是研究最透彻、激活效应最显著的非生物胁迫因素。拟南芥中的*Copia*类LTR反转录转座子*ONSEN*（又称*ATCOPIA78*）在常温下完全沉默，在37℃高温处理下转录水平会上升数百至数千倍[待确认]。高温既直接激活热激转录因子，也引发核小体局部解体与异染色质去压缩，使RNA聚合酶Ⅱ进入原本封闭的转座子区域。

**干旱与盐碱胁迫（drought and salinity stress）**引起的水分亏缺和高渗透压会诱导脱落酸（ABA）等胁迫激素大量积累，重塑全基因组转录调控网络。多种植物均表现出这一响应。在玉米、水稻、小麦以及多年生木本植物（如杨树和葡萄）中，干旱处理均能诱导特定*Copia*和*Gypsy*家族以及基因邻近MITEs转录激活，并伴随局部CHH甲基化水平的动态波动[待确认]。

在**病原菌侵染与生物胁迫（pathogen infection）**下，细菌、真菌、卵菌或病毒侵染会激活植物免疫防御，启动水杨酸（SA）与茉莉酸（JA）信号通路，其间常伴随全局或局部DNA去甲基化重编程（部分由主动去甲基化酶或RdDM成员下调介导），以促进抗病基因（如NLR基因）快速诱导表达，同时也顺带释放了抗病基因簇周围的转座子；例如烟草*Copia*元件*Tnt1*在烟草花叶病毒、细菌提取物或真菌激发子处理下会被强烈激活[待确认]。机械损伤也能触发类似反应。**机械损伤（mechanical wounding）**（如叶片撕裂、虫咬或嫁接）会迅速触发茉莉酸信号与局部愈伤组织再生程序，强力诱导*Tnt1*、*Tto1*等植物反转录转座子转录[待确认]。

离体组织培养的扰动十分剧烈。在科研与作物繁育中，**组织培养与原生质体再生（tissue culture）**（包括愈伤组织诱导、体细胞胚发生及原生质体再生）常带来强烈的表观遗传波动。离体培养的高浓度外源植物激素（生长素与细胞分裂素）以及剧烈的细胞去分化与再分化过程，会导致全基因组DNA低甲基化，尤其是CG和CHG甲基化的部分丢失。水稻中的*Copia*类反转录转座子*Tos17*在正常田间植株中高度甲基化且完全静默，在组织培养中会被强烈激活并发生高频转座插入，再生为完整植株后又恢复甲基化沉默[待确认]。第3.2.4节提到的油棕*Karma*元件在组培中发生去甲基化导致“套果”畸形，以及葡萄体细胞胚再生过程中偶发的无性系表观变异，均源于组织培养对转座子沉默的冲击。

### 5.3.2 转座子启动子区的胁迫响应顺式元件与短暂激活的生物学后果

许多活跃的植物转座子（尤其是LTR反转录转座子）会在自身启动子区（如LTR的U3区）携带与宿主胁迫响应基因一致的**顺式调控元件（*cis*-regulatory elements）**，主动借用宿主的胁迫信号通路。拟南芥*ONSEN*是最典型的例子。其5'-LTR的U3区嵌入了典型的热激元件（heat shock elements，HSE）基序；高温条件下，宿主核心热激转录因子**HSFA2**被激活入核，既结合热激蛋白（HSP）基因启动子启动抗热防御，也高亲和力结合*ONSEN*的LTR启动子，招募RNA聚合酶Ⅱ启动高水平转录[待确认]。类似地，烟草*Tnt1*的U3区含类似宿主防卫基因启动子的BII盒（BII-box）等顺式元件，响应病原菌激发子与机械损伤信号；血橙*Tcs1* LTR元件的U3区则携带低温响应顺式元件，在寒冷季节被低温激活[待确认]。从自私DNA的演化逻辑看，这类元件在宿主生长顺利时保持沉默以躲避纯化选择，一旦宿主遭遇严重逆境、表观防御松动，便借用宿主转录因子苏醒并尝试复制。

研究中必须严格区分**转录激活（transcriptional activation）**与**实际转座插入（transposition / mobilization）**。两者在植物中远非一回事。分析转录组（RNA-seq）数据时，某转座子在高温或干旱下表达量上调100倍，并不意味着它在基因组中大量跳跃；在野生型植物中，绝大多数胁迫诱导的激活仅停留在短暂的转录层面，很少转化为可遗传的新拷贝插入。*ONSEN*的经典实验清楚证明了转录后的阻断机制：在野生型拟南芥中，高温虽诱导了大量*ONSEN*全长RNA转录，细胞质中甚至合成了大量游离的染色体外线性cDNA（eclDNA），但后代植株中几乎检测不到新的*ONSEN*基因组插入；相反，在丧失24-nt siRNA合成能力的*nrpd1*（Pol IV突变体）中施加相同高温处理，*ONSEN*不仅大量转录，后代植株还爆发了高频率的新插入事件[待确认]。即使高温暂时突破转录沉默，宿主的siRNA和RdDM通路仍能在恢复期降解残余转录本、阻断cDNA整合，并迅速重建DNA甲基化。

即便很少直接引发转座风暴，短暂激活仍会带来三方面的生物学后果。当携带胁迫响应顺式元件的转座子插入宿主基因上游时，它在逆境下的短暂激活可直接充当该基因的胁迫诱导型启动子或增强子，使邻近基因获得热激、低温或抗病诱导表达能力，例如*ONSEN*新插入位点常赋予邻近基因热激诱导特性，血橙*Tcs1*赋予*Ruby*基因冷诱导花青素合成能力。逆境还会留下局部表观印记。转座子去甲基化与再甲基化有时并不完全可逆，可能在局部基因座留下持续数天、数周甚至跨代的表观遗传印记（epigenetic memory），微调植物对后续重复胁迫的响应速度。如果剧烈胁迫恰好发生在花序分生组织发育阶段，且局部表观防御因突变或衰老减弱，极少数逃逸并完成整合的新转座子拷贝就会进入生殖系，成为群体中新的可遗传插入多态性（TIP）。

### 5.3.3 植物生殖发育中的表观遗传重编程与小RNA跨细胞防御

生殖系中的转座插入才会遗传给后代。在有性生殖生物中，体细胞（如叶片或根系）内的转座子跳跃会随个体死亡而消失（无性繁殖植物除外），只有发生在生殖系细胞（精细胞、卵细胞及早期胚胎）中的插入才会永久传递，直接威胁物种基因组完整性。哺乳动物在原始生殖细胞和受精卵早期经历几乎全基因组范围的DNA甲基化擦除与重建，以被子植物为代表的高等植物则采取不同策略：植物在生殖系中高度保留CG和CHG甲基化的跨代连续性，同时利用配子体中的伴侣细胞（companion cells）主动去甲基化激活转座子并产生大量小RNA，再跨细胞转运至紧邻生殖细胞中，加固下一代配子的转座子沉默防线[待确认]。

被子植物成熟花粉粒包含两类命运截然不同的细胞：体积庞大、负责萌发花粉管输送养分但不参与受精遗传的**营养细胞（vegetative cell）**，以及包裹在其细胞质内、直接参与双受精的两个**精细胞（sperm cells）**。营养核在发育中发生剧烈的表观重编程。花粉发育过程中，染色质重塑因子DDM1在**花粉营养核（vegetative nucleus）**中停止表达，导致着丝粒和近着丝粒异染色质去压缩；主动DNA去甲基化酶**DME（DEMETER）**则在营养核中特异性高表达，主动擦除大量转座子位点的DNA甲基化[待确认]。失去束缚的转座子在营养核中大规模转录，但由于营养核在花粉管受精后便会退化消亡，其中的转座活动不危及下一代基因组。营养核转录出的转座子RNA被迅速加工成大量21-nt和22-nt（以及部分24-nt）**表观激活型siRNA（easiRNAs）**，经由细胞间通道（如胞间连丝或特定转运机制）跨细胞转运至紧邻的精细胞中，在精细胞内制导并强化同源转座子位点的DNA甲基化与转录沉默，使传递给受精卵的父本基因组保持静默[待确认]。

雌配子体（胚囊）发育与双受精后的种子形成过程中也存在类似机制。受精前，主动DNA去甲基化酶DME在**中央细胞（central cell）**中特异性表达（紧邻的卵细胞中不表达），对母本基因组中的大量转座子及基因侧翼重复序列进行大规模主动去甲基化。双受精后，该母本特异的去甲基化状态被继承到三倍体**胚乳（endosperm）**中：一方面导致胚乳中母本来源基因组显著低甲基化，驱动被子植物胚乳广泛的**基因组印记（genomic imprinting）**（即特定基因仅表达母本或父本等位基因）；另一方面，中央细胞和胚乳中去甲基化的转座子被激活并产生大量母本来源的24-nt siRNA。经典假说认为，这些小RNA能够跨细胞转运至卵细胞和发育中的二倍体胚胎，从母本端加固胚胎转座子沉默[待确认]。这一假说目前仍有争议。学界对胚乳产生的siRNA能在多大程度上跨越胚乳与胚胎之间的物理屏障进入胚胎尚无定论，部分近年研究表明，胚胎自身在发育中后期自主启动的RdDM通路同样发挥核心作用[待确认]。

### 5.3.4 “基因组冲击”假说在现代多组学时代的验证与修正

1983年，Barbara McClintock在诺贝尔奖演讲（1984年发表于*Science*）中，基于玉米染色体断裂和杂交实验的长期观察，提出了**“基因组冲击”（genomic shock）假说**[待确认]。她认为，真核生物基因组遭遇远缘杂交、染色体断裂、病毒侵染或多倍化等剧烈内部结构或外部环境危机时，会感知这种冲击并主动释放沉睡转座子（控制元件），引发大规模基因组重排、突变和表达重编程，为物种寻找新的演化出路。现代多组学技术定量检验了这一假说。进入高通量转录组（RNA-seq）、全基因组亚硫酸氢盐测序（WGBS）和小RNA测序（sRNA-seq）时代后，植物学家以人工合成异源多倍体（如拟南芥、小麦、油菜、棉花、烟草等）和种间杂交体系为模型，对假说展开系统评估，既证实了其中的部分洞见，也作出了关键修正。

杂交与多倍化确实能触发局部激活。当两个在演化上分化了数百万年的亲本物种发生远缘杂交并加倍形成异源多倍体时，两套携带不同转座子组成和不同siRNA库的亚基因组进入同一个细胞核。由于亚基因组间存在**小RNA不匹配（siRNA mismatch）**与表观遗传调控因子的剂量失衡，部分原本在亲本中沉默的转座子位点会出现显著的DNA甲基化丢失（尤其是CHH甲基化重塑）与24-nt siRNA丰度剧变。在人工合成的异源四倍体拟南芥（*Arabidopsis suecica*）、新合成的异源六倍体小麦以及种间杂交水稻中，研究者均观测到特定LTR反转录转座子或DNA转座子家族的转录去抑制、局部甲基化变异以及邻近基因表达的非加性改变[待确认]。

但全基因组转座大爆发并不常见。早期部分学者曾预期远缘杂交或多倍化会引发全基因组转座子失控跳跃，但大规模全基因组重测序和定量转录组分析一致表明，实际反应要克制得多。在绝大多数新合成异源多倍体和杂交种中，超过90%至95%的转座子拷贝在整个杂交与加倍过程中保持高度甲基化和彻底沉默，宿主的DDM1和MET1维持体系抗冲击能力很强。真正响应的往往只是极少数年轻的、原本处于表观沉默边缘的特定转座子家族，而且在同一家族内部，也常只有少数位于特定染色质微环境的拷贝发生去甲基化。

转录激活与实际转座扩增之间同样存在明显壁垒。在许多杂交和多倍化案例中，虽然部分转座子的RNA表达量显著上升，但真正转化为全基因组大规模新插入（transposition burst）的案例相对罕见，且多在随后几个自交世代内被重建的RdDM通路重新压制回沉默状态。现代演化生物学也修正了目的论解读。杂交与多倍化引发的转座子活化，是两套独立演化的表观遗传沉默系统突然融合时产生的机械性失调与短暂漏洞；在漫长的自然选择或人工育种中，只有极少数由这种失调偶然产生的新变异被保留下来，推动了新多倍体物种的生态适应。

在范例作物葡萄属（*Vitis*）的育种实践中，欧亚种（*V. vinifera*）与美洲种或东亚野生种（如山葡萄 *V. amurensis*、圆叶葡萄 *V. rotundifolia*）的远缘种间杂交常用于导入抗病和抗寒基因，现代葡萄脱毒快繁也高度依赖组织培养技术。这些操作均会扰动局部表观稳态。种间杂交带来的亚基因组表观互作以及组培诱导的局部去甲基化，容易导致特定转座子家族沉默松动，成为产生新表观等位基因和体细胞变异的重要来源。

## 本章参考文献

- doi:10.1038/nrg2719

---

## 补充图（开放来源与机制示意）

![F ch05 pirna heterochromatin](../figures/external_20261224/F_ch05_pirna_heterochromatin.png)

***图 5.2 | 动物 piRNA 与植物 RdDM 小 RNA 沉默通路对照及转座子异染色质边界调控。** **a**，动物生殖系胞质中的 piRNA 乒乓扩增循环（ping-pong cycle）：与 Aubergine/PIWI 结合的反义初级 piRNA（24–31 nt，5' 端偏好 U）在第 10–11 位核苷酸间切割正义转座子 mRNA，产生 10 位偏好 A 的正义次级 piRNA 并装载至 Ago3；Ago3 复合物再切割反义 piRNA 簇转录本，重新生成反义 5'-U piRNA，同时核内 PIWI 引导 H3K9me3 介导的转录沉默。**b**，植物细胞核内的经典 RdDM 通路：RNA 聚合酶 IV（Pol IV）转录转座子产生单链 RNA，经 RDR2 合成双链 RNA 并由 DCL3 切割为 24-nt siRNA，装载到 AGO4 后引导从头甲基转移酶 DRM2 结合至 Pol V 骨架转录本，建立 CG/CHG/CHH 全背景从头 DNA 甲基化，并与 H3K9me2/CMT3 形成维持强化环路。**c**，转座子边界的异染色质顺式扩散与主动边界维持：若缺乏制衡，转座子上的 H3K9me2 与 DNA 甲基化会向邻近宿主基因启动子扩散并抑制转录；植物主动 DNA 去甲基化酶（ROS1/DME）在转座子—基因交界处精准修剪甲基化，既保持转座子静默又保护邻近宿主基因正常表达。数据来源：基于第 5 章（5.1–5.2 节）宿主表观遗传沉默机制绘制的概念示意图。*
来源：Original mechanism schematic created for TE-Lib；许可：CC BY 4.0。

![SCH ch05 methylation maintenance h3k9 loop](../figures/external_20261224/SCH_ch05_methylation_maintenance_h3k9_loop.png)

*SCH_ch05_methylation_maintenance_h3k9_loop.png（Guohui Xie; Xuan Du; Hongmiao Hu; Jiamu Du (2025). Molecular Mechanisms Underlying the Establishment, Maintenance, and Removal of DNA Methylation in Plants. [Xie et al., Annual Review of Plant Biology 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC7617993/). doi:10.1146/annurev-arplant-083123-054357；PMC7617993 (Figure 2)，CC BY 4.0）。*
来源：Guohui Xie; Xuan Du; Hongmiao Hu; Jiamu Du (2025). Molecular Mechanisms Underlying the Establishment, Maintenance, and Removal of DNA Methylation in Plants. [Xie et al., Annual Review of Plant Biology 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC7617993/). doi:10.1146/annurev-arplant-083123-054357；PMC7617993 (Figure 2)；链接：[https://doi.org/10.1146/annurev-arplant-083123-054357](https://doi.org/10.1146/annurev-arplant-083123-054357)；许可：CC BY 4.0。

![SCH ch05 rddm canonical noncanonical](../figures/external_20261224/SCH_ch05_rddm_canonical_noncanonical.png)

*SCH_ch05_rddm_canonical_noncanonical.png（[Wikimedia Commons: File:RdDM pathway summary.png](https://commons.wikimedia.org/wiki/File:RdDM_pathway_summary.png) (—)，CC BY 4.0）。*
来源：[Wikimedia Commons: File:RdDM pathway summary.png](https://commons.wikimedia.org/wiki/File:RdDM_pathway_summary.png) (—)；许可：CC BY 4.0。

![SCH ch05 rddm functions stress reproduction](../figures/external_20261224/SCH_ch05_rddm_functions_stress_reproduction.png)

*SCH_ch05_rddm_functions_stress_reproduction.png（[Wikimedia Commons: File:RdDM biological functions.png](https://commons.wikimedia.org/wiki/File:RdDM_biological_functions.png) (—)，CC BY 4.0）。*
来源：[Wikimedia Commons: File:RdDM biological functions.png](https://commons.wikimedia.org/wiki/File:RdDM_biological_functions.png) (—)；许可：CC BY 4.0。

![SCH ch05 reproductive te silencing pollen seed](../figures/external_20261224/SCH_ch05_reproductive_te_silencing_pollen_seed.png)

*SCH_ch05_reproductive_te_silencing_pollen_seed.png（E. Kejnovsky; P. Jedlicka; M. Lexa; Z. Kubat (2025). Factors determining chromosomal localization of transposable elements in plants. [Kejnovsky et al., Plant Biology 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12477314/). doi:10.1111/plb.70057；PMC12477314 (Fig. 4)，CC BY 4.0）。*
来源：E. Kejnovsky; P. Jedlicka; M. Lexa; Z. Kubat (2025). Factors determining chromosomal localization of transposable elements in plants. [Kejnovsky et al., Plant Biology 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12477314/). doi:10.1111/plb.70057；PMC12477314 (Fig. 4)；链接：[https://doi.org/10.1111/plb.70057](https://doi.org/10.1111/plb.70057)；许可：CC BY 4.0。

![SCH ch05 ros1 dna demethylation](../figures/external_20261224/SCH_ch05_ros1_dna_demethylation.png)

*SCH_ch05_ros1_dna_demethylation.png（Guohui Xie; Xuan Du; Hongmiao Hu; Jiamu Du (2025). Molecular Mechanisms Underlying the Establishment, Maintenance, and Removal of DNA Methylation in Plants. [Xie et al., Annual Review of Plant Biology 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC7617993/). doi:10.1146/annurev-arplant-083123-054357；PMC7617993 (Figure 3)，CC BY 4.0）。*
来源：Guohui Xie; Xuan Du; Hongmiao Hu; Jiamu Du (2025). Molecular Mechanisms Underlying the Establishment, Maintenance, and Removal of DNA Methylation in Plants. [Xie et al., Annual Review of Plant Biology 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC7617993/). doi:10.1146/annurev-arplant-083123-054357；PMC7617993 (Figure 3)；链接：[https://doi.org/10.1146/annurev-arplant-083123-054357](https://doi.org/10.1146/annurev-arplant-083123-054357)；许可：CC BY 4.0。

![SCH ch05 te silencing layers ddm1 h1](../figures/external_20261224/SCH_ch05_te_silencing_layers_ddm1_h1.png)

*SCH_ch05_te_silencing_layers_ddm1_h1.png（Melody Nicolau; Nathalie Picault; Guillaume Moissiard (2021). The Evolutionary Volte-Face of Transposable Elements: From Harmful Jumping Genes to Major Drivers of Genetic Innovation. [Nicolau et al., Cells 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8616336/). doi:10.3390/cells10112952；PMC8616336 (Figure 1)，CC BY 4.0）。*
来源：Melody Nicolau; Nathalie Picault; Guillaume Moissiard (2021). The Evolutionary Volte-Face of Transposable Elements: From Harmful Jumping Genes to Major Drivers of Genetic Innovation. [Nicolau et al., Cells 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8616336/). doi:10.3390/cells10112952；PMC8616336 (Figure 1)；链接：[https://doi.org/10.3390/cells10112952](https://doi.org/10.3390/cells10112952)；许可：CC BY 4.0。

![P ch05 arabidopsis rosette](../figures/external_20261224/P_ch05_arabidopsis_rosette.png)

*莲座期的拟南芥（Arabidopsis thaliana）。图片：Unknown authorUnknown author，CC BY 2.5，来自 Wikimedia Commons。*
来源：[File:Arabidopsis thaliana rosette.png](https://commons.wikimedia.org/wiki/File:Arabidopsis_thaliana_rosette.png)；许可：CC BY 2.5。

![P ch05 tobacco plant deli 1905](../figures/external_20261224/P_ch05_tobacco_plant_deli_1905.jpg)

*约 1905 年在德利（苏门答腊）拍摄的烟草植株和一片烟叶。图片：Kleingrothe, C.J.，Public domain，来自 Wikimedia Commons。*
来源：[File:KITLV - 26868 - Kleingrothe, C.J. - Medan - Tobacco plant and tobacco leaf, Deli - circa 1905.tif](https://commons.wikimedia.org/wiki/File:KITLV_-_26868_-_Kleingrothe,_C.J._-_Medan_-_Tobacco_plant_and_tobacco_leaf,_Deli_-_circa_1905.tif)；许可：Public domain。

