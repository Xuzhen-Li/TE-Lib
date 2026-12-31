# TE-Lib

English | [中文](README.zh.md)

TE-Lib collects knowledge, software and workflows for transposable elements (TEs) in plant and other eukaryotic genomes. It has a book in Chinese on TE biology and classification, one page per TE type, a catalogue of TE software sorted by analysis step, and one tested route from raw TE discovery to a trusted TE library. Grapevine (*Vitis*) is the worked example. The methods apply to other genomes.

This repository was formerly named vitis-te. GitHub redirects the old links.

## Try the toy pipeline

The toy scripts need Python 3 and numpy. They use a planted LTR-like insertion, not real *Vitis* data.

```bash
git clone https://github.com/Xuzhen-Li/TE-Lib.git
cd TE-Lib
bash scripts/run_toy_pipeline.sh OUTDIR
```

On the tested run (seed 5), the two planted LTRs differed at 10 of 200 sites (p = 0.05). Details are in [scripts/README.md](scripts/README.md) and [testdata/README.md](testdata/README.md).

## Where to go

Knowledge first, then software, then workflow. Every page is indexed by topic in [docs/KNOWLEDGE_MAP.md](docs/KNOWLEDGE_MAP.md).

| Part | Use it to | Where |
|---|---|---|
| Book (in Chinese) | learn TE biology, classification, host effects and what is known in grapevine | [book/](book/README.md); [illustrated combined edition](book/illustrated_v3_p2d/TE_BOOK_illustrated_v3_p2d.md) |
| Topics | find everything on one topic in one place | [docs/KNOWLEDGE_MAP.md](docs/KNOWLEDGE_MAP.md) |
| TE types | read one page per TE class or order | [docs/types/](docs/types/README.md) |
| Detection | sequence signatures, tools and pipelines, and the soft-mask hand-off | [signatures.md](docs/detection/signatures.md); [tools_and_pipelines.md](docs/detection/tools_and_pipelines.md); [softmask_handoff.md](docs/detection/softmask_handoff.md) |
| Host effects | how hosts silence TEs and how TEs affect genes | [docs/host/](docs/host/README.md) |
| Software | compare 198 tools, pipelines and databases by analysis step | [docs/software/](docs/software/README.md); [catalog/SOFTWARE_AUTHORITY.tsv](catalog/SOFTWARE_AUTHORITY.tsv) |
| Workflow | follow one route from discovery to a trusted library | [docs/WORKFLOW.md](docs/WORKFLOW.md) |
| Grapevine example | grapevine genomes, libraries and known results | [docs/vitis/](docs/vitis/README.md) |
| Scripts and test data | run a small toy pipeline | [scripts/](scripts/README.md); [testdata/](testdata/README.md) |
| Figures | see the schematics | [figures/](figures/README.md) |
| Sources and checks | see which sources were read and which DOIs were checked | [SOURCES_READ.tsv](SOURCES_READ.tsv); [DOI_CHECKS.tsv](DOI_CHECKS.tsv); [CHANGELOG.md](CHANGELOG.md) |
| Chinese pages | read the same structure in Chinese | [README.zh.md](README.zh.md) |

## The default workflow

![TE library workflow](figures/guide/te_workflow_v2.png)

The default route is EDTA, then TEtrimmer, then TEsorter, then a CDS-gated trusted library, then soft-masking or panEDTA. Only the trusted gated library may be used as `--curatedlib` or for gene soft-masking. The decision tree is in [docs/WORKFLOW.md](docs/WORKFLOW.md).

```bash
EDTA.pl --genome assembly.fa --species others --sensitive 1 --anno 1 --u RATE --threads 32
```

Set `--u` explicitly and record its source. A grape value for `--u` is [待确认].

## Related repositories

Gene-model annotation is in [gene-structure-annotation](https://github.com/Xuzhen-Li/gene-structure-annotation), which also documents the grapevine TE library used for gene soft-masking in [docs/TE_LIBRARY.md](https://github.com/Xuzhen-Li/gene-structure-annotation/blob/main/docs/TE_LIBRARY.md). Functional annotation is in [gene-function-annotation](https://github.com/Xuzhen-Li/gene-function-annotation). PAV graphs and graph tools are in [vitis-pangenome](https://github.com/Xuzhen-Li/vitis-pangenome).

## Sources

DOI title-match checks are in [DOI_CHECKS.tsv](DOI_CHECKS.tsv), with a short note in [DOI_CHECKS.NOTES.md](DOI_CHECKS.NOTES.md). Sources opened for catalogue claims are in [SOURCES_READ.tsv](SOURCES_READ.tsv).

Author: Xuzhen Li, [ORCID](https://orcid.org/0000-0003-3670-6657)

## Licence

Code in this repository (scripts, pipeline files, configuration examples and tests) is under the [MIT License](LICENSE). Text, tables and figures made for this repository are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Figures reproduced from published papers keep the licence of their source, as given in each caption. Details are in [NOTICE.md](NOTICE.md).

## Catalogue sections

The software catalogue used to be on this page. Older links to those sections still land here; each line below leads to the same section in the software guide.

<a id="software-by-analysis-step"></a>

- [Software by analysis step](docs/software/README.md)
<a id="complete-pipelines-and-the-steps-they-cover"></a>

- [Complete pipelines and the steps they cover](docs/software/README.md#1-complete-pipelines-and-the-steps-they-cover)
<a id="complete-pipelines-paper-lab-and-authority"></a>

- [Complete pipelines: paper, lab and authority](docs/software/README.md#1-complete-pipelines-and-the-steps-they-cover)
<a id="family-finders-and-read-based-repeat-discovery"></a>

- [Family finders and read-based repeat discovery](docs/software/README.md#2-family-finders-and-read-based-repeat-discovery)
<a id="ltr-retrotransposon-detection"></a>

- [LTR retrotransposon detection](docs/software/README.md#3-ltr-retrotransposon-detection)
<a id="tir-mite-helitron-and-sine-detection"></a>

- [TIR, MITE, Helitron and SINE detection](docs/software/README.md#4-tir-mite-helitron-and-sine-detection)
<a id="curation-redundancy-reduction-and-library-qc"></a>

- [Curation, redundancy reduction and library QC](docs/software/README.md#5-curation-redundancy-reduction-and-library-qc)
<a id="classification"></a>

- [Classification](docs/software/README.md#6-classification)
<a id="masking-annotation-and-cleaning-of-annotations"></a>

- [Masking, annotation and cleaning of annotations](docs/software/README.md#7-masking-annotation-and-cleaning-of-annotations)
<a id="insertion-age-landscape-and-horizontal-transfer"></a>

- [Insertion age, landscape and horizontal transfer](docs/software/README.md#8-insertion-age-landscape-and-horizontal-transfer)
<a id="insertion-polymorphism-short-reads"></a>

- [Insertion polymorphism: short reads](docs/software/README.md#9-insertion-polymorphism-short-reads)
<a id="insertion-polymorphism-long-reads-and-call-annotation"></a>

- [Insertion polymorphism: long reads and call annotation](docs/software/README.md#10-insertion-polymorphism-long-reads-and-call-annotation)
<a id="insertion-polymorphism-assemblies-pangenomes-and-graphs"></a>

- [Insertion polymorphism: assemblies, pangenomes and graphs](docs/software/README.md#11-insertion-polymorphism-assemblies-pangenomes-and-graphs)
<a id="insertion-polymorphism-plant-resources-and-other-inputs"></a>

- [Insertion polymorphism: plant resources and other inputs](docs/software/README.md#12-insertion-polymorphism-plant-resources-and-other-inputs)
<a id="te-expression-and-small-rna"></a>

- [TE expression and small RNA](docs/software/README.md#13-te-expression-and-small-rna)
<a id="visualization"></a>

- [Visualization](docs/software/README.md#14-visualization)
<a id="polyploid-subgenomes-and-tandem-repeats"></a>

- [Polyploid subgenomes and tandem repeats](docs/software/README.md#15-polyploid-subgenomes-and-tandem-repeats)
<a id="databases-and-libraries-general"></a>

- [Databases and libraries: general](docs/software/README.md#16-databases-and-libraries-general)
<a id="databases-and-libraries-plants"></a>

- [Databases and libraries: plants](docs/software/README.md#17-databases-and-libraries-plants)
<a id="databases-and-libraries-grapevine-vitis"></a>

- [Databases and libraries: grapevine (Vitis)](docs/software/README.md#18-databases-and-libraries-grapevine-vitis)
<a id="simulation-and-benchmarking"></a>

- [Simulation and benchmarking](docs/software/README.md#19-simulation-and-benchmarking)
<a id="community-indexes-and-cross-links"></a>

- [Community indexes and cross-links](docs/software/README.md#20-community-indexes-and-cross-links)
<a id="practical-workflow"></a>

- [Practical workflow](docs/WORKFLOW.md)
