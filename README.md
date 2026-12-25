# Notes on ChIP-seq and other-seq-related tools

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![PR's Welcome](https://img.shields.io/badge/PRs-welcome-brightgreen.svg?style=flat)](http://makeapullrequest.com) 

ChIP-seq, ATAC-seq related tools and genomics data analysis resources. Please, [contribute and get in touch](CONTRIBUTING.md)! See [MDmisc notes](https://github.com/mdozmorov/MDmisc_notes) for other programming and genomics-related notes.

# Table of contents

<!-- START doctoc generated TOC please keep comment here to allow auto update -->
<!-- DON'T EDIT THIS SECTION, INSTEAD RE-RUN doctoc TO UPDATE -->


- [Databases](#databases)
  - [Motif DBs](#motif-dbs)
- [ChIP-seq](#chip-seq)
  - [ChIP-seq pipelines](#chip-seq-pipelines)
    - [Normalization](#normalization)
    - [CUT&RUN](#cutrun)
  - [Quality control](#quality-control)
  - [Peaks](#peaks)
  - [Enhancers](#enhancers)
  - [Visualization](#visualization)
  - [Intersections](#intersections)
  - [Motif analysis](#motif-analysis)
  - [Differential peak detection](#differential-peak-detection)
  - [Enrichment](#enrichment)
  - [Interpretation](#interpretation)
  - [Excludable](#excludable)
- [DNase-seq](#dnase-seq)
- [ATAC-seq](#atac-seq)
  - [ATAC-seq pipelines](#atac-seq-pipelines)
- [Histone-seq](#histone-seq)
  - [Broad peak analysis](#broad-peak-analysis)
- [Technology](#technology)
- [Machine learning](#machine-learning)
- [Misc](#misc)

<!-- END doctoc generated TOC please keep comment here to allow auto update -->

## Databases

- <a name="screen">[SCREEN](https://screen.wenglab.org/)</a> - ENCODE4 registry of cis-regulatory elements database, expanded using STARR-seq, reporter assays, CRISPR, and transgenic mouse assays. 2,373,014 human cCREs and 926,843 mouse cCREs, covering 21% of the human and 9% of the mouse genomes, annotated with potential functions. Eight categories based on distance to annotated transcription start sites (TSSs) and combinations of biochemical signals. Includes silencers (REST motifs), two categories: enhancer/silencer and pure silencer. MAFF and MAFK dynamic enhancers. [Supplementary data](https://users.moore-lab.org/ENCODE-cCREs/Supplementary-Data/). GitHub: [SCREEN2.0](https://github.com/weng-lab/SCREEN2.0), [VESPA](https://github.com/Moore-Lab-UMass/VESPA), [ENCODE4](https://github.com/weng-lab/ENCODE-cCREs/tree/master/Version-4). <details>
    <summary>Paper</summary>
    Moore, Jill E., Henry E. Pratt, Kaili Fan, Nishigandha Phalke, Jonathan Fisher, Shaimae I. Elhajjajy, Gregory Andrews, et al. “An Expanded Registry of Candidate Cis-Regulatory Elements.” Nature, ahead of print, January 7, 2026. https://doi.org/10.1038/s41586-025-09909-9.
</details>

- <a name="cistromedb">[Cistrome DB v3.0](http://db3.cistrome.org/browser)</a> - a resource of ChIP-seq, ATAC-seq, and DNase-seq data from humans and mice. One-page interface to search by target gene and cell type, by genomic region, or find similar BED sets for the uploaded BED. Previous version: [Cistrome DB](http://cistrome.org/db/#/) - ChIP-seq peaks for TFs, histone modifications, DNase/ATAC. Downloadable cell type-specific, hg38 BED files. [Toolkit](http://dbtoolkit.cistrome.org/) to answer questions like "What factors regulate your gene of interest?", "What factors bind in your interval?", "What factors have a significant binding overlap with your peak set?" <details>
    <summary>Paper</summary>
    Taing, Len, Ariaki Dandawate, Sehi L’Yi, Nils Gehlenborg, Myles Brown, and Clifford A Meyer. “Cistrome Data Browser: Integrated Search, Analysis and Visualization of Chromatin Data.” Nucleic Acids Research 52, no. D1 (January 5, 2024): D61–D66. https://doi.org/10.1093/nar/gkad1069.

    Zheng, Rongbin, Changxin Wan, Shenglin Mei, Qian Qin, Qiu Wu, Hanfei Sun, Chen-Hao Chen, et al. “Cistrome Data Browser: Expanded Datasets and New Tools for Gene Regulatory Analysis.” Nucleic Acids Research 47, no. D1 (January 8, 2019): D729–35. https://doi.org/10.1093/nar/gky1094.

    Mei, Shenglin, Qian Qin, Qiu Wu, Hanfei Sun, Rongbin Zheng, Chongzhi Zang, Muyuan Zhu, et al. “Cistrome Data Browser: A Data Portal for ChIP-Seq and Chromatin Accessibility Data in Human and Mouse.” Nucleic Acids Research 45, no. D1 (January 4, 2017): D658–62. https://doi.org/10.1093/nar/gkw983.
</details>

- <a name="c4sdb">[C4S DB](https://c4s.site/)</a> - Comprehensive Collection and Comparison for ChIP-Seq Database. Over 16K human ChIP-seq experiments. Data aligned to GRCh37 (hs37d5) genome. "Gene browser" and "global similarity" views. Search for gene symbol, tissue/cell line, ChIP target, sample description/ID. <details>
    <summary>Paper</summary>
    Anzawa, Hayato, and Kengo Kinoshita. “C4S DB: Comprehensive Collection and Comparison for ChIP-Seq Database.” Journal of Molecular Biology 435, no. 14 (July 2023): 168157. https://doi.org/10.1016/j.jmb.2023.168157.
</details>

- <a name="ananastra">[ANANASTRA](https://ananastra.autosome.org/)</a> - ANnotation and enrichment ANalysis of Allele-Specific TRAnscription factor binding at SNPs. Annotates a given list of SNPs with allele-specific binding events across a wide range of transcription factors and cell types using [ADASTRA](#adastra). Enrichment analysis of SNPs in cell type-specific TFBSs (Fisher's exact, one-sided). [API](https://ananastra.autosome.org/api/v4/). <details>
    <summary>Paper</summary>
    Boytsov, Alexandr, Sergey Abramov, Ariuna Z Aiusheeva, Alexandra M Kasianova, Eugene Baulin, Ivan A Kuznetsov, Yurii S Aulchenko, et al. “ANANASTRA: Annotation and Enrichment Analysis of Allele-Specific Transcription Factor Binding at SNPs.” Nucleic Acids Research 50, no. W1 (July 5, 2022): W51–W56. https://doi.org/10.1093/nar/gkac262.
</details>

- <a name="remap">[ReMap](https://remap.univ-amu.fr/)</a> is an integrative analysis of Homo sapiens, Mus musculus and Arabidopsis thaliana transcriptional regulators from DNA-binding experiments such as ChIP-seq, ChIP-exo, DAP-seq from public sources (GEO, ENCODE, ENA). Human hg38 and Arabidopsis TAIR10. All peaks, non-redundant peaks, cis-Regulatory Modules. [GitHub](https://github.com/remap-cisreg). [Download](https://remap.univ-amu.fr/download_page) genomic coordinates. <details>
    <summary>Paper</summary>
    Hammal, Fayrouz, Pierre de Langen, Aurélie Bergon, Fabrice Lopez, and Benoit Ballester. “ReMap 2022: A Database of Human, Mouse, Drosophila and Arabidopsis Regulatory Regions from an Integrative Analysis of DNA-Binding Sequencing Experiments.” Nucleic Acids Research 50, no. D1 (January 7, 2022): D316–25. https://doi.org/10.1093/nar/gkab996.

    Chèneby, Jeanne, Zacharie Ménétrier, Martin Mestdagh, Thomas Rosnet, Allyssa Douida, Wassim Rhalloussi, Aurélie Bergon, Fabrice Lopez, and Benoit Ballester. “ReMap 2020: A Database of Regulatory Regions from an Integrative Analysis of Human and Arabidopsis DNA-Binding Sequencing Experiments.” Nucleic Acids Research 48, no. D1 (January 8, 2020): D180–88. https://doi.org/10.1093/nar/gkz945.
</details>

- <a name="unibind">[UniBind database](https://unibind.uio.no/)</a> - TFBS predictions of approx. 56 million TFBSs with experimental and computational support for direct TF-DNA interactions for 644 TFs in > 1000 cell lines and tissues. Processed approx. 10,000 public ChIP-seq datasets from nine species using [ChIP-eat](#chipeat). ChIP-eat combines both computational (high PWM score) and experimental (centrality to ChIP-seq peak summit) support to find high-confidence direct TF-DNA interactions in a ChIP-seq experiment-specific manner, uses the DAMO tool. Input data - [ReMap](#remap) 2018 and [GTRD](#gtrd). Robust and permissive collections. Over 197,000 cis-regulatory modules. [Downloads](https://unibind.uio.no/downloads/) of BED, FASTA, PWMs, [Tracks for the UCSC GenomeBrowser](https://unibind.uio.no/genome-tracks/), [API](https://unibind.uio.no/api/), [Enrichment analysis, online](https://unibind.uio.no/enrichment/) with or without background, differential enrichment. [UniBind Enrichment BitBucket](https://bitbucket.org/CBGR/unibind_enrichment/src/master/). <details>
    <summary>Paper</summary>
    Puig, Rafael Riudavets, Paul Boddie, Aziz Khan, Jaime Abraham Castro-Mondragon, and Anthony Mathelier. “UniBind: Maps of High-Confidence Direct TF-DNA Interactions across Nine Species.” BMC Genomics 22, no. 1 (June 26, 2021): 482. https://doi.org/10.1186/s12864-021-07760-6.

    Gheorghe, Marius, Geir Kjetil Sandve, Aziz Khan, Jeanne Chèneby, Benoit Ballester, and Anthony Mathelier. “A Map of Direct TF–DNA Interactions in the Human Genome.” Nucleic Acids Research 47, no. 4 (February 28, 2019): e21. https://doi.org/10.1093/nar/gky1210.
</details>

- <a name="adastra">[ADASTRA](https://adastra.autosome.org)</a> - the database of Allelic Dosage-corrected Allele-Specific human Transcription factor binding sites (over 500K sites across 1073 human TFs and 649 cell types, reprocessed data from [GTRD](#gtrd), pipeline at [GitHub](https://github.com/autosome-ru/ADASTRA-pipeline)) at nearly 270K SNPs. Background Allele Dosage (BAD) maps. Many SNPs overlap eQTLs. <details>
    <summary>Paper</summary>
    Abramov, Sergey, Alexandr Boytsov, Daria Bykova, Dmitry D. Penzar, Ivan Yevshin, Semyon K. Kolmykov, Marina V. Fridman, et al. “Landscape of Allele-Specific Transcription Factor Binding in the Human Genome.” Nature Communications 12, no. 1 (May 12, 2021): 2751. https://doi.org/10.1038/s41467-021-23007-0.
</details>

- <a name="gtrd">[GTRD](http://gtrd.biouml.org)</a> - transcription factor binding sites and data (ChIP-seq, ChIP-exo, DNase-seq, MNase-seq, ATAC-seq, RNA-seq), uniformly processed, over 35K experiments. Seven species, TFs linked to [CIS-BP](#cisbp). All cell types are assigned an ontology. Experiment search, processed data/peaks download (BED, bigBed, bigWig). <details>
    <summary>Paper</summary>
    Kolmykov, Semyon, Ivan Yevshin, Mikhail Kulyashov, Ruslan Sharipov, Yury Kondrakhin, Vsevolod J Makeev, Ivan V Kulakovskiy, Alexander Kel, and Fedor Kolpakov. “GTRD: An Integrated View of Transcription Regulation.” Nucleic Acids Research 49, no. D1 (January 8, 2021): D104–11. https://doi.org/10.1093/nar/gkaa1057.

    Yevshin, Ivan, Ruslan Sharipov, Tagir Valeev, Alexander Kel, and Fedor Kolpakov. “GTRD: A Database of Transcription Factor Binding Sites Identified by ChIP-Seq Experiments.” Nucleic Acids Research 45, no. D1 (January 4, 2017): D61–D67. https://doi.org/10.1093/nar/gkw951.
</details>

- <a name="htftarget">[hTFtarget](http://bioinfo.life.hust.edu.cn/hTFtarget/)</a> - database of TF-gene target regulations from >7K human ChIP-seq experiments. <details>
    <summary>Paper</summary>
    Zhang, Qiong, Wei Liu, Hong-Mei Zhang, Gui-Yan Xie, Ya-Ru Miao, Mengxuan Xia, and An-Yuan Guo. “hTFtarget: A Comprehensive Database for Regulations of Human Transcription Factors and Their Targets.” Genomics, Proteomics & Bioinformatics 18, no. 2 (April 1, 2020): 120–28. https://doi.org/10.1016/j.gpb.2019.09.006.
</details>

- <a name="chipatlas">[ChIP-Atlas](http://chip-atlas.org/)</a> - a large database and analysis suite of public ChIP-seq and DNase-seq experiments (Over 76K experiments, SRA uniformly processed data). Analyses: **Visualization** of peaks in IGV browser, BED file download, **Target genes** identification, **Colocalization** of factors (antigens), **Enrichment analysis** - permutation enrichment of BED regions, with custom background possible. [GitHub](https://github.com/shinyaoki/chipatlas/tree/master/sh), [Documentation](https://github.com/inutano/chip-atlas/wiki). <details>
    <summary>Paper</summary>
    Oki, Shinya, Tazro Ohta, Go Shioi, Hideki Hatanaka, Osamu Ogasawara, Yoshihiro Okuda, Hideya Kawaji, Ryo Nakaki, Jun Sese, and Chikara Meno. “ChIP-Atlas: A Data-Mining Suite Powered by Full Integration of Public ChIP-Seq Data.” EMBO Reports 19, no. 12 (December 1, 2018): e46255. https://doi.org/10.15252/embr.201846255.
</details>

- <a name="trrust">[TRRUST](https://www.grnpedia.org/trrust/)</a> database (Transcriptional Regulatory Relationships Unraveled by Sentence-based Text mining). Over 8K regulatory interactions for 800 TFs in human, and over 6K interactions for 828 mouse TFs. Mouse and human TF regulatory networks overlap, complement each other. More information than in PAZAR, TFactS, TRED, TFe databases. [Download](https://www.grnpedia.org/trrust/downloadnetwork.php), TSV format. [Tools](https://www.grnpedia.org/trrust/Network_search_form.php): 1. Search a gene, 2. Enrichment of key regulators for query genes. <details>
    <summary>Paper</summary>
    Han, Heonjong, Jae-Won Cho, Sangyoung Lee, Ayoung Yun, Hyojin Kim, Dasom Bae, Sunmo Yang, et al. “TRRUST v2: An Expanded Reference Database of Human and Mouse Transcriptional Regulatory Interactions.” Nucleic Acids Research 46, no. D1 (January 4, 2018): D380–86. https://doi.org/10.1093/nar/gkx1013.
</details>

- <a name="codex">[CODEX ChIP-seq](http://codex.stemcells.cam.ac.uk/)</a> - CODEX provides access to processed and curated NGS experiments, including ChIP-Seq (transcription factors and histones), RNA-Seq and DNase-Seq. Human, mouse. Download tracks, analyze correlations, motifs, compare between organisms, more. <details>
    <summary>Paper</summary>
    Sánchez-Castillo, Manuel, David Ruau, Adam C. Wilkinson, Felicia S.L. Ng, Rebecca Hannah, Evangelia Diamanti, Patrick Lombard, Nicola K. Wilson, and Berthold Gottgens. “CODEX: A Next-Generation Sequencing Experiment Database for the Haematopoietic and Embryonic Stem Cell Communities.” Nucleic Acids Research 43, no. D1 (January 28, 2015): D1117–23. https://doi.org/10.1093/nar/gku895.
</details>

### Motif DBs

- <a name="hocomoco">[HOCOMOCO](https://hocomoco11.autosome.org/)</a> (Homo sapiens comprehensive model collection) - TFBS models and PWMs. Human- and mouse-specific models. HOCOMOCO v11 contains binding models for 453 mouse and 680 human transcription factors and includes 1302 mononucleotide and 576 dinucleotide position weight matrices. Uniformly processed data from [GTRD](#gtrd), peaks called with four peak callers ([MACS](#macs3), SISSRs, GEM, PICS). Used [ChIPMunk](https://autosome.org/ChIPMunk/) in four computational models, including using DNA shape. Added [MoLoTool](https://molotool.autosome.org/), a web app to scan DNA sequences for TFBSs with PWMs. One model per TF is manually selected. Twice as many models as in JASPAR. <details>
    <summary>Paper</summary>
    Kulakovskiy, Ivan V, Ilya E Vorontsov, Ivan S Yevshin, Ruslan N Sharipov, Alla D Fedorova, Eugene I Rumynskiy, Yulia A Medvedeva, et al. “HOCOMOCO: Towards a Complete Collection of Transcription Factor Binding Models for Human and Mouse via Large-Scale ChIP-Seq Analysis.” Nucleic Acids Research 46, no. D1 (January 4, 2018): D252–59. https://doi.org/10.1093/nar/gkx1106.

    Kulakovskiy, Ivan V., Ilya E. Vorontsov, Ivan S. Yevshin, Anastasiia V. Soboleva, Artem S. Kasianov, Haitham Ashoor, Wail Ba-alawi, et al. “HOCOMOCO: Expansion and Enhancement of the Collection of Transcription Factor Binding Sites Models.” Nucleic Acids Research 44, no. D1 (January 4, 2016): D116–25. https://doi.org/10.1093/nar/gkv1249.

    Kulakovskiy, Ivan V., Yulia A. Medvedeva, Ulf Schaefer, Artem S. Kasianov, Ilya E. Vorontsov, Vladimir B. Bajic, and Vsevolod J. Makeev. “HOCOMOCO: A Comprehensive Collection of Human Transcription Factor Binding Sites Models.” Nucleic Acids Research 41, no. D1 (January 1, 2013): D195–202. https://doi.org/10.1093/nar/gks1089.
</details>

- <a name="cisbp">[CIS-BP](http://cisbp.ccbr.utoronto.ca/index.php)</a> (The Catalog of Inferred Sequence Binding Preferences) - database of inferred sequence binding preferences. DNA sequence preferences for >1,000 TFs encompassing 54 different DBD classes from 131 diverse eukaryotes. PBM microarray assays to analyze TF binding preferences. Closely related DBDs (70% Amino Acid identity) almost always have very similar DNA sequence preferences, enabling inference of motifs for approx. 34% of the 70,000 known or predicted eukaryotic TFs. Tools to scan a single sequence for TF binding, two sequences for differential TF binding (including SNP effect scan), protein scan, motif scan. Bulk download of PWMs, protein sequences, TF information, logos. <details>
    <summary>Paper</summary>
    Weirauch, Matthew T., Ally Yang, Mihai Albu, Atina G. Cote, Alejandro Montenegro-Montero, Philipp Drewe, Hamed S. Najafabadi, et al. “Determination and Inference of Eukaryotic Transcription Factor Sequence Specificity.” Cell 158, no. 6 (September 2014): 1431–43. https://doi.org/10.1016/j.cell.2014.08.009.
</details>

- <a name="swissregulon">[SwissRegulon](https://swissregulon.unibas.ch/sr/)</a> - a database of regulatory motifs (PWMs) across model organisms (prokaryotes, eukaryotes). Data partly comes from JASPAR and TRANSFAC, reprocessing of ChIP-seq experiments. GBrowse for browsing TFBSs. Other tools. <details>
    <summary>Paper</summary>
    Pachkov, Mikhail, Piotr J. Balwierz, Phil Arnold, Evgeniy Ozonov, and Erik van Nimwegen. “SwissRegulon, a Database of Genome-Wide Annotations of Regulatory Sites: Recent Updates.” Nucleic Acids Research 41, no. D1 (January 2013): D214–20. https://doi.org/10.1093/nar/gks1145.
</details>

## ChIP-seq

- [ChIP-seq-analysis](https://github.com/crazyhottommy/ChIP-seq-analysis) - ChIP-seq analysis notes from Ming Tang

### ChIP-seq pipelines

- <a name="rgt">[Regulatory Genomics Toolbox](http://www.regulatory-genomics.org)</a> (RGT) - Python library and set of tools for the integrative analysis of high throughput regulatory genomics data. [GitHub](https://github.com/CostaLab/reg-gen).
    - HINT (Hmm-based IdeNtification of Transcription factor footprints) is a framework for detection of DNA footprints from DNase-Seq and histone modification ChIP-Seq data.
    - Motif Analysis tools allow the search for motifs with binding sites enriched in particular genomic regions.
    - ODIN and THOR are HMM-based approaches to detect and analyse differential peaks in pairs of ChIP-seq data. 
    - RGT-Viz is a collection of tests for association analysis and tools for visualization of genomic data such as files in BED and BAM format.
    - Triplex Domain Finder (TDF) statistically characterizes the triple helix potential of RNA and DNA regions. <details>
    <summary>Paper</summary>
    Li, Zhijian, Chao-Chung Kuo, Fabio Ticconi, Mina Shaigan, Julia Gehrmann, Eduardo Gade Gusmao, Manuel Allhoff, Martin Manolov, Martin Zenke, and Ivan G. Costa. “RGT: A Toolbox for the Integrative Analysis of High Throughput Regulatory Genomics Data.” BMC Bioinformatics 24, no. 1 (March 6, 2023): 79. https://doi.org/10.1186/s12859-023-05184-5.

    Kuo, Chao-Chung, Sonja Hänzelmann, Nevcin Sentürk Cetin, Stefan Frank, Barna Zajzon, Jens-Peter Derks, Vijay Suresh Akhade, et al. “Detection of RNA–DNA Binding Sites in Long Noncoding RNAs.” Nucleic Acids Research 47, no. 6 (April 8, 2019): e32. https://doi.org/10.1093/nar/gkz037.

    Allhoff, Manuel, Kristin Seré, Juliana F. Pires, Martin Zenke, and Ivan G. Costa. “Differential Peak Calling of ChIP-Seq Signals with Replicates with THOR.” Nucleic Acids Research 44, no. 20 (November 16, 2016): e153. https://doi.org/10.1093/nar/gkw680.

    Allhoff, Manuel, Kristin Seré, Heike Chauvistré, Qiong Lin, Martin Zenke, and Ivan G. Costa. “Detecting Differential Peaks in ChIP-Seq Signals with ODIN.” Bioinformatics 30, no. 24 (December 15, 2014): 3467–75. https://doi.org/10.1093/bioinformatics/btu722.

    Gusmao, Eduardo G., Christoph Dieterich, Martin Zenke, and Ivan G. Costa. “Detection of Active Transcription Factor Binding Sites with the Combination of DNase Hypersensitivity and Histone Modifications.” Bioinformatics 30, no. 22 (November 15, 2014): 3143–51. https://doi.org/10.1093/bioinformatics/btu519.
</details>

- <a name="chipap">[ChIP-AP](https://github.com/JSuryatenggara/ChIP-AP)</a> - ChIP-seq analysis pipeline integrating multiple tools and peak callers (FastQC, Clumpify and BBDuk from the BBMap Suite, Trimmomatic, BWA, Samtools, [deepTools](#deeptools), [MACS2](#macs3), GEM, SICER2, HOMER, [Genrich](#genrich), IDR, and the MEME-Suite). QC, cleanup, alignment, peak-calling, pathway analysis. High-confidence peaks based on overlaps by different peak callers. Input - single- or paired-end FASTQ files or aligned BAM files. Conda installable. Command line and GUI. [Documentation](https://github.com/JSuryatenggara/ChIP-AP/wiki/ChIP-AP-Guide). <details>
    <summary>Paper</summary>
    Suryatenggara, Jeremiah, Kol Jia Yong, Danielle E Tenen, Daniel G Tenen, and Mahmoud A Bassal. “ChIP-AP: An Integrated Analysis Pipeline for Unbiased ChIP-Seq Analysis.” Briefings in Bioinformatics 23, no. 1 (January 17, 2022): bbab537. https://doi.org/10.1093/bib/bbab537.
</details>

- <a name="chips">[CHIPS](https://github.com/liulab-dfci/chips)</a> - A Snakemake pipeline for quality control and reproducible processing of chromatin profiling data (ChIP-seq, ATAC-seq). Alignment, extensive QC, peak calling, downstream analysis (annotation, motif finding, putative targets). Generates an HTML report, plotly interactive plots. Distributed as a Conda recipe. <details>
    <summary>Paper</summary>
    Taing, Len, Gali Bai, Clara Cousins, Paloma Cejas, Xintao Qiu, Zachary T. Herbert, Myles Brown, et al. “CHIPS: A Snakemake Pipeline for Quality Control and Reproducible Processing of Chromatin Profiling Data.” F1000Research 10 (June 30, 2021): 517. https://doi.org/10.12688/f1000research.52878.1.
</details>

- <a name="crunch">[Crunch](http://crunch.unibas.ch/)</a> - Completely Automated Analysis of ChIP-seq Data. <details>
    <summary>Paper</summary>
    Berger, Severin, Mikhail Pachkov, Phil Arnold, Saeed Omidi, Nicholas Kelley, Silvia Salatino, and Erik van Nimwegen. “Crunch: Integrated Processing and Modeling of ChIP-Seq Data in Terms of Regulatory Motifs.” Genome Research 29, no. 7 (July 2019): 1164–77. https://doi.org/10.1101/gr.239319.118.
</details>

- <a name="chipeat">[ChIP-eat](https://bitbucket.org/CBGR/chip-eat/src/master/)</a> - a pipeline for aligning reads, calling peaks, predicting TFBSs. <details>
    <summary>Paper</summary>
    Gheorghe, Marius, Geir Kjetil Sandve, Aziz Khan, Jeanne Chèneby, Benoit Ballester, and Anthony Mathelier. “A Map of Direct TF–DNA Interactions in the Human Genome.” Nucleic Acids Research 47, no. 4 (February 28, 2019): e21. https://doi.org/10.1093/nar/gky1210.
</details>

- <a name="chilin">[ChiLin](https://github.com/cfce/chilin)</a> - QC, peak calling, motif analysis for ChIP-seq and DNase-seq data used by [CistromeDB](#cistromedb). References to other tools. <details>
    <summary>Paper</summary>
    Qin, Qian, Shenglin Mei, Qiu Wu, Hanfei Sun, Lewyn Li, Len Taing, Sujun Chen, et al. “ChiLin: A Comprehensive ChIP-Seq and DNase-Seq Quality Control and Analysis Pipeline.” BMC Bioinformatics 17, no. 1 (October 3, 2016): 404. https://doi.org/10.1186/s12859-016-1274-4.
</details>

- [ENCODE3 pipeline v1 specifications](https://docs.google.com/document/d/1lG_Rd7fnYgRpSIqrIfuVlAz2dW1VaSQThzk836Db99c/edit#heading=h.9ecc41kilcvq)

- <a name="aquas">[AQUAS](https://github.com/kundajelab/chipseq_pipeline)</a> ChIP-seq processing pipeline - The AQUAS pipeline is based on the ENCODE (phase-3) transcription factor and histone ChIP-seq pipeline specifications. Deprecated since June 2018, replaced by the ENCODE DCC [chip-seq-pipeline2](https://github.com/ENCODE-DCC/chip-seq-pipeline2).

- <a name="chipline">[ChIPLine](https://github.com/ay-lab/ChIPLine)</a> - a pipeline for ChIP-seq analysis.

#### Normalization

- <a name="chipin">[CHIPIN](https://github.com/BoevaLab/CHIPIN)</a> - ChIP-seq Intersample Normalization using gene expression. Assumption - non-differential genes should have non-differential peaks. <details>
    <summary>Paper</summary>
    Polit, Lélia, Gwenneg Kerdivel, Sebastian Gregoricchio, Michela Esposito, Christel Guillouf, and Valentina Boeva. “CHIPIN: ChIP-Seq Inter-Sample Normalization Based on Signal Invariance across Transcriptionally Constant Genes.” BMC Bioinformatics 22, no. 1 (August 17, 2021): 407. https://doi.org/10.1186/s12859-021-04320-3.
</details>

- <a name="s3norm">[S3norm](https://github.com/guanjue/S3norm)</a> - ChIP-seq normalization to sequencing depth AND signal-to-noise ratio to the common reference. Negative Binomial for modeling background, convert counts to -log10(p-values), use monotonic nonlinear model to match the means of the common peaks and backgrounds in two datasets. <details>
    <summary>Paper</summary>
    Xiang, Guanjue, Cheryl A Keller, Belinda Giardine, Lin An, Qunhua Li, Yu Zhang, and Ross C Hardison. “S3norm: Simultaneous Normalization of Sequencing Depth and Signal-to-Noise Ratio in Epigenomic Data.” Nucleic Acids Research 48, no. 8 (May 7, 2020): e43. https://doi.org/10.1093/nar/gkaa105.
</details>

- <a name="bamscale">[BAMscale](https://github.com/ncbi/BAMscale)</a> - BAMscale is a one-step tool for either 1) quantifying and normalizing the coverage of peaks or 2) generating scaled BigWig files for easy visualization of commonly used DNA-seq capture-based methods. <details>
    <summary>Paper</summary>
    Pongor, Lorinc S., Jacob M. Gross, Roberto Vera Alvarez, Junko Murai, Sang-Min Jang, Hongliang Zhang, Christophe Redon, et al. “BAMscale: Quantification of Next-Generation Sequencing Peaks and Generation of Scaled Coverage Tracks.” Epigenetics & Chromatin 13, no. 1 (April 22, 2020): 21. https://doi.org/10.1186/s13072-020-00343-x.
</details>

#### CUT&RUN

- <a name="cutruntools2">[CUT&RUNTools 2.0](https://github.com/fl-yu/CUT-RUNTools-2.0)</a> - extended functionality to handle single-cell data, data normalization, peak calling ([MACS2](#macs3), [SEACR](#seacr)), dimensionality reduction (Latent Semantic Indexing), downstream functional analysis. <details>
    <summary>Paper</summary>
    Yu, Fulong, Vijay G Sankaran, and Guo-Cheng Yuan. “CUT&RUNTools 2.0: A Pipeline for Single-Cell and Bulk-Level CUT&RUN and CUT&Tag Data Analysis.” Bioinformatics 38, no. 1 (December 22, 2021): 252–54. https://doi.org/10.1093/bioinformatics/btab507.
</details>

- [Methods with detailed commands of CUT&RUN data analysis](https://www.biorxiv.org/content/10.1101/2020.08.31.272856v1.full-text) - from the bioRxiv version of Vinjamur et al. <details>
    <summary>Paper</summary>
    Vinjamur, Divya S., Qiuming Yao, Mitchel A. Cole, Connor McGuckin, Chunyan Ren, Jing Zeng, Mir Hossain, et al. “ZNF410 Represses Fetal Globin by Singular Control of CHD4.” Nature Genetics 53, no. 5 (May 2021): 719–28. https://doi.org/10.1038/s41588-021-00843-w.
</details>

- <a name="cutruntools">[CUT&RUNTools](https://bitbucket.org/qzhudfci/cutruntools/src/master/)</a> - a pipeline to fully process CUT&RUN data and identify protein binding and genomic footprinting from antibody-targeted primary cleavage data. Implemented in R, Python, and Bash, runs under SLURM job submission. At the core, creates a cut matrix from enzyme cleavage data. Compared with Atactk and Centipede. (Tested, didn't work) <details>
    <summary>Paper</summary>
    Zhu, Qian, Nan Liu, Stuart H. Orkin, and Guo-Cheng Yuan. “CUT&RUNTools: A Flexible Pipeline for CUT&RUN Processing and Footprint Analysis.” Genome Biology 20, no. 1 (September 9, 2019): 192. https://doi.org/10.1186/s13059-019-1802-4.
</details>

- <a name="seacr">[SEACR](https://seacr.fredhutch.org/)</a> (Sparse Enrichment Analysis for CUT&RUN) peak caller for CUT&RUN data. Data-driven, calls peaks with respect to global background or IgG control. Compared to [MACS2](#macs3) and HOMER, more precise and maintains true positive rate at low read depth. Better at calling wide peaks. Input - bedGraph, output - BED. Command line and [web server](https://seacr.fredhutch.org/) <details>
    <summary>Paper</summary>
    Meers, Michael P., Dan Tenenbaum, and Steven Henikoff. “Peak Calling by Sparse Enrichment Analysis for CUT&RUN Chromatin Profiling.” Epigenetics & Chromatin 12, no. 1 (July 12, 2019): 42. https://doi.org/10.1186/s13072-019-0287-4.
</details>

- CUT&Tag technology, Cleavage Under Targets and Tagmentation. Compared with CUT&RUN, which uses MNase, it uses Tn5 transposase, with reactions performed within intact cells, performed on a solid support (tethered). Better suited for low cell numbers, low cost. Tested on H3K27me3 and RNAPII profiling in K562, compared with the same CUT&RUN data. Sharper peaks, nearly 20X more than ChIP-seq. Compared with ATAC-seq in K562, H3K4me2, better signal-to-noise ratio, even at low sequencing depth. Tested using NPAT and CTCF transcription factors. Methods - alignment (bowtie2) and peak calling ([MACS2](#macs3)) settings. <details>
    <summary>Paper</summary>
    Kaya-Okur, Hatice S., Steven J. Wu, Christine A. Codomo, Erica S. Pledger, Terri D. Bryson, Jorja G. Henikoff, Kami Ahmad, and Steven Henikoff. “CUT&Tag for Efficient Epigenomic Profiling of Small Samples and Single Cells.” Nature Communications 10, no. 1 (April 29, 2019): 1930. https://doi.org/10.1038/s41467-019-09982-5.
</details>

- CUT&RUN technology, chromatin profiling strategy, antibody-targeted controlled cleavage by micrococcal nuclease. Cost-efficient, low input requirements, easier. <details>
    <summary>Paper</summary>
    Skene, Peter J, and Steven Henikoff. “An Efficient Targeted Nuclease Strategy for High-Resolution Mapping of DNA Binding Sites.” eLife 6 (January 16, 2017): e21856. https://doi.org/10.7554/eLife.21856.
</details>

- [CUT&Tag Data Processing and Analysis Tutorial](https://yezhengstat.github.io/CUTTag_tutorial/)

### Quality control

- <a name="chipqc">[ChIPQC](https://bioconductor.org/packages/ChIPQC/)</a> - Quality metrics for ChIP-seq data <details>
    <summary>Paper</summary>
    Carroll, Thomas S., Ziwei Liang, Rafik Salama, Rory Stark, and Ines de Santiago. “Impact of Artifact Removal on ChIP Quality Metrics in ChIP-Seq and ChIP-Exo Data.” Frontiers in Genetics 5 (April 10, 2014): 75. https://doi.org/10.3389/fgene.2014.00075.
</details>

- <a name="phantompeakqualtools">[phantompeakqualtools](https://github.com/kundajelab/phantompeakqualtools)</a> - This package computes informative enrichment and quality measures for ChIP-seq/DNase-seq/FAIRE-seq/MNase-seq data. It can also be used to obtain robust estimates of the predominant fragment length or characteristic tag shift values in these assays. <details>
    <summary>Paper</summary>
    Landt, Stephen G., Georgi K. Marinov, Anshul Kundaje, Pouya Kheradpour, Florencia Pauli, Serafim Batzoglou, Bradley E. Bernstein, et al. “ChIP-Seq Guidelines and Practices of the ENCODE and modENCODE Consortia.” Genome Research 22, no. 9 (September 2012): 1813–31. https://doi.org/10.1101/gr.136184.111.

    Kharchenko, Peter V, Michael Y Tolstorukov, and Peter J Park. “Design and Analysis of ChIP-Seq Experiments for DNA-Binding Proteins.” Nature Biotechnology 26, no. 12 (December 2008): 1351–59. https://doi.org/10.1038/nbt.1508.
</details>

### Peaks

- Benchmarking of 14 ChIP-seq tools for peak calling and differential analysis (described in [supplementary](https://academic.oup.com/bib/article/17/6/953/2453197#47712124)). Experimental and simulated data, narrow and broad peaks, with/without input, replicates. DEG enrichment analysis. Poor agreement. [MACS2](#macs3) performs OK for sharp peaks. [Figure 7](https://academic.oup.com/view-large/figure/47712115/bbv110f7p.tif) - decision tree for tool selection. <details>
    <summary>Paper</summary>
    Steinhauser, Sebastian, Nils Kurzawa, Roland Eils, and Carl Herrmann. “A Comprehensive Comparison of Tools for Differential ChIP-Seq Analysis.” Briefings in Bioinformatics 17, no. 6 (November 2016): 953–66. https://doi.org/10.1093/bib/bbv110.
</details>

- <a name="macs3">[MACS3](https://github.com/macs3-project/MACS)</a> - additions include direct FRAG-file processing, barcode-restricted pseudobulk and cluster-level single-cell ATAC-seq analysis, [hmmratac](#hmmratac) method for ATAC-seq, callvar module for variant calling, interface with Python/Jupyter, R/Bioconductor [MACSr](https://www.bioconductor.org/packages/MACSr/). <details>
    <summary>Paper</summary>
    Doherty, Philippa, Qiang Hu, Zihan Zhuang, Hong Zhang, Sai Charan Penikalapati, Song Liu, and Tao Liu. “MACS3: A Peak-Calling Platform for Bulk and Single-Cell Regulatory Genomics.” Genomics, Proteomics & Bioinformatics, ahead of print, September 16, 2026. https://doi.org/10.1093/gpbjnl/qzag097.

    Zhang, Yong, Tao Liu, Clifford A Meyer, Jérôme Eeckhoute, David S Johnson, Bradley E Bernstein, Chad Nusbaum, et al. “Model-Based Analysis of ChIP-Seq (MACS).” Genome Biology 9, no. 9 (September 17, 2008): R137. https://doi.org/10.1186/gb-2008-9-9-r137.
</details>

- <a name="lanceotron">[LanceOtron](https://github.com/LHentges/LanceOtron)</a> - deep learning-based peak caller from TF and histone ChIP-seq, ATAC-seq, DNase-seq. Input - bigWig coverage file (+input, if available). Image recognition using wide and deep model (logistic regression producing enrichment scores, CNN, multilayer perceptron, Fig. 1c, Methods). Trained on hand-labeled data. Outperforms [MACS2](#macs3). Visualization using [MLV genome visualization](https://github.com/Hughes-Genome-Group/mlv) software. [Website](https://lanceotron.molbiol.ox.ac.uk/) with videos, documentation. <details>
    <summary>Paper</summary>
    Hentges, Lance D, Martin J Sergeant, Christopher B Cole, Damien J Downes, Jim R Hughes, and Stephen Taylor. “LanceOtron: A Deep Learning Peak Caller for Genome Sequencing Experiments.” Bioinformatics 38, no. 18 (September 15, 2022): 4255–63. https://doi.org/10.1093/bioinformatics/btac525.
</details>

- <a name="zerone">[Zerone](https://github.com/nanakiksc/zerone)</a> - combine multiple ChIP-seq profiles into one discretized profile. HMM with zero-inflated negative multinomial emissions across windowed genome. QC using SVM trained on ENCODE data to distinguish good from bad samples. Requires two negative controls. Compared against peaks called by [MACS](#macs3), BayesPeak, JAMM. <details>
    <summary>Paper</summary>
    Cuscó, Pol, and Guillaume J. Filion. “Zerone: A ChIP-Seq Discretizer for Multiple Replicates with Built-in Quality Control.” Bioinformatics 32, no. 19 (October 1, 2016): 2896–902. https://doi.org/10.1093/bioinformatics/btw336.
</details>

- <a name="triform">[triform](https://bioconductor.org/packages/release/bioc/html/triform.html)</a> - finds enriched regions (peaks) in transcription factor ChIP-sequencing data. <details>
    <summary>Paper</summary>
    Kornacker, Karl, Morten Beck Rye, Tony Håndstad, and Finn Drabløs. “The Triform Algorithm: Improved Sensitivity and Specificity in ChIP-Seq Peak Finding.” BMC Bioinformatics 13, no. 1 (July 24, 2012): 176. https://doi.org/10.1186/1471-2105-13-176.
</details>

- <a name="mosaics">[mosaics](https://bioconductor.org/packages/release/bioc/html/mosaics.html)</a> - This package provides functions for fitting MOSAiCS and MOSAiCS-HMM, a statistical framework to analyze one-sample or two-sample ChIP-seq data of transcription factor binding and histone modification. <details>
    <summary>Paper</summary>
    Kuan, Pei Fen, Dongjun Chung, Guangjin Pan, James A. Thomson, Ron Stewart, and Sündüz Keleş. “A Statistical Framework for the Analysis of ChIP-Seq Data.” Journal of the American Statistical Association 106, no. 495 (September 2011): 891–903. https://doi.org/10.1198/jasa.2011.ap09706.
</details>

- <a name="genrich">[Genrich](https://github.com/jsh58/Genrich)</a> - Detecting sites of genomic enrichment in ChIP-seq and ATAC-seq. Unpublished but [highly tested and recommended](https://informatics.fas.harvard.edu/atac-seq-guidelines.html).

### Enhancers

- <a name="cenhancer">[CenhANCER](https://cenhancer.chenzxlab.cn/#/)</a> - a cancer enhancer database, curating public H3K27ac ChIP-seq data from 805 primary tissue samples and 671 cell line samples across 41 cancer types. 57 029 408 typical enhancers, 978 411 super-enhancers and 226 726 enriched transcription factors. Annotated with SNPs. Table 1 - comparison with other resources (CancerEnD, OncoBase, OncoCis, ENdb, DiseaseEnhancer, SEdb, SEanalysis). <details>
    <summary>Paper</summary>
    Luo, Zhi-Hui, Meng-Wei Shi, Yuan Zhang, Dan-Yang Wang, Yi-Bo Tong, Xue-Ling Pan, and ShanShan Cheng. “CenhANCER: A Comprehensive Cancer Enhancer Database for Primary Tissues and Cell Lines.” Database 2023 (May 18, 2023): baad022. https://doi.org/10.1093/database/baad022.
</details>

- <a name="raedb">[RAEdb](http://www.computationalbiology.cn/RAEdb/index.php)</a> - enhancer database. Enhancers identified from STARR-seq and MPRA studies. Epromoters - promoters containing enhancers. Human (hg38)/mouse (mm10) data, select cell lines. BED/FASTQ download. Links to EnhancerAtlas, VISTA, SuperEnhancer databases. <details>
    <summary>Paper</summary>
    Cai, Zena, Ya Cui, Zhiying Tan, Gaihua Zhang, Zhongyang Tan, Xinlei Zhang, and Yousong Peng. “RAEdb: A Database of Enhancers Identified by High-Throughput Reporter Assays.” Database 2019 (January 1, 2019): bay140. https://doi.org/10.1093/database/bay140.
</details>

- <a name="lily">[LILY](https://github.com/BoevaLab/LILY)</a> - a pipeline by the Boeva lab for detection of super-enhancers using H3K27ac ChIP-seq data, which includes explicit correction for copy number variation inherent to cancer samples. The pipeline is based on the [ROSE](#rose) algorithm originally developed by the Young lab. <details>
    <summary>Paper</summary>
    Boeva, Valentina, Caroline Louis-Brennetot, Agathe Peltier, Simon Durand, Cécile Pierre-Eugène, Virginie Raynal, Heather C Etchevers, et al. “Heterogeneity of Neuroblastoma Cell Identity Defined by Transcriptional Circuitries.” Nature Genetics 49, no. 9 (September 2017): 1408–13. https://doi.org/10.1038/ng.3921.
</details>

- <a name="rose">[ROSE](https://bitbucket.org/young_computation/rose)</a> - rank-ordering of super-enhancers using H3K27ac ChIP-seq data, by the Young lab. <details>
    <summary>Paper</summary>
    Whyte, Warren A., David A. Orlando, Denes Hnisz, Brian J. Abraham, Charles Y. Lin, Michael H. Kagey, Peter B. Rahl, Tong Ihn Lee, and Richard A. Young. “Master Transcription Factors and Mediator Establish Super-Enhancers at Key Cell Identity Genes.” Cell 153, no. 2 (April 2013): 307–19. https://doi.org/10.1016/j.cell.2013.03.035.

    Lovén, Jakob, Heather A. Hoke, Charles Y. Lin, Ashley Lau, David A. Orlando, Christopher R. Vakoc, James E. Bradner, Tong Ihn Lee, and Richard A. Young. “Selective Inhibition of Tumor Oncogenes by Disruption of Super-Enhancers.” Cell 153, no. 2 (April 2013): 320–34. https://doi.org/10.1016/j.cell.2013.03.036.
</details>

### Visualization

- <a name="chase">[ChAsE](http://chase.cs.univie.ac.at/overview)</a> - Chromatin Analysis & Exploration Tool. <details>
    <summary>Paper</summary>
    Younesy, Hamid, Cydney B. Nielsen, Matthew C. Lorincz, Steven J.M. Jones, Mohammad M. Karimi, and Torsten Möller. “ChAsE: Chromatin Analysis and Exploration Tool.” Bioinformatics 32, no. 21 (November 1, 2016): 3324–26. https://doi.org/10.1093/bioinformatics/btw382.
</details>

- <a name="deeptools">[deepTools](https://deeptools.readthedocs.io/en/develop/)</a> - a suite of Python tools particularly developed for the efficient analysis and visualization of high-throughput sequencing data, such as ChIP-seq, RNA-seq or MNase-seq. [deepStats](https://github.com/gtrichard/deepStats) - a statistical toolbox with additional tools for deepTools and genomic signals. <details>
    <summary>Paper</summary>
    Ramírez, Fidel, Devon P Ryan, Björn Grüning, Vivek Bhardwaj, Fabian Kilpert, Andreas S Richter, Steffen Heyne, Friederike Dündar, and Thomas Manke. “deepTools2: A Next Generation Web Server for Deep-Sequencing Data Analysis.” Nucleic Acids Research 44, no. W1 (July 8, 2016): W160–65. https://doi.org/10.1093/nar/gkw257.
</details>

- <a name="easeq">[EaSeq](https://easeq.net/downloadeaseq/)</a> - peak calling ([MACS](#macs3)), visualization, and analysis of ChIP-seq experiments. GUI, Windows-based, stand-alone. Figure 1, 3 - range of functionality, compared with other tools. [Description of tools](http://easeq.net/tools.pdf), [visualization examples](http://easeq.net/plots.pdf), [workflow examples](http://easeq.net/examples.pdf). <details>
    <summary>Paper</summary>
    Lerdrup, Mads, Jens Vilstrup Johansen, Shuchi Agrawal-Singh, and Klaus Hansen. “An Interactive Environment for Agile Analysis and Visualization of ChIP-Sequencing Data.” Nature Structural & Molecular Biology 23, no. 4 (April 2016): 349–57. https://doi.org/10.1038/nsmb.3180.
</details>

- [Visualizations of ChIP-seq data using heatmaps](https://www.biostars.org/p/180314/)

- <a name="chromheatmap">[ChromHeatMap](https://bioconductor.org/packages/release/bioc/html/ChromHeatMap.html)</a> - Heat map plotting by genome coordinate.

- <a name="bam2wig">[BAM2WIG](http://www.epigenomes.ca/tools-and-software)</a> - a flexible tool to generate read coverage profile (WIG file) from a BAM file.

- <a name="pygv">[pygv](https://github.com/manzt/pygv)</a> - a minimal, scriptable IGV-like genome browser for Python

### Intersections

- <a name="bedsect">[BedSect](https://imgsb.org/bedsect/)</a> - web server for intersection analysis of genomic regions, UpSet and correlation plots. Gene-centric, GREAT enrichment analysis. Integrated with the [GTRD](#gtrd) database. [GitHub](https://github.com/sraghav-lab/Bedsect). <details>
    <summary>Paper</summary>
    Mishra, Gyan Prakash, Arup Ghosh, Atimukta Jha, and Sunil Kumar Raghav. “BedSect: An Integrated Web Server Application to Perform Intersection, Visualization, and Functional Annotation of Genomic Regions from Multiple Datasets.” Frontiers in Genetics 11 (February 5, 2020): 3. https://doi.org/10.3389/fgene.2020.00003.
</details>

- <a name="intervene">[Intervene](https://asntech.shinyapps.io/intervene/)</a> - command line and web server for Venn diagrams of overlaps of genomic regions (up to six sets), UpSet plot, correlation heatmap. Python (pybedtools, Seaborn, Matplotlib) and R (UpSetR, Corrplot, Venerable). [GitHub](https://github.com/asntech/intervene), [BitBucket](https://bitbucket.org/CBGR/intervene/src/master/). <details>
    <summary>Paper</summary>
    Khan, Aziz, and Anthony Mathelier. “Intervene: A Tool for Intersection and Visualization of Multiple Gene or Genomic Region Sets.” BMC Bioinformatics 18, no. 1 (May 31, 2017): 287. https://doi.org/10.1186/s12859-017-1708-7.
</details>

### Motif analysis

- <a name="memes">[memes](https://github.com/snystrom/memes/)</a> - an R package interfacing the MEME suite (DREME, AME, FIMO, TOMTOM). Uses the universalmotif_df R/Bioconductor object to make results compatible across tools. De novo motif discovery, differential motifs, known motif enrichment analysis. Visualization capabilities. Case example on ChIP-seq peaks in Drosophila wing development. Requires installation of the MEME suite. Docker container with RStudio and everything configured. [Bioconductor](https://bioconductor.org/packages/memes/), [pkgdown website](https://snystrom.github.io/memes-manual/index.html). <details>
    <summary>Paper</summary>
    Nystrom, Spencer L., and Daniel J. McKay. “Memes: A Motif Analysis Environment in R Using Tools from the MEME Suite.” PLOS Computational Biology 17, no. 9 (September 27, 2021): e1008991. https://doi.org/10.1371/journal.pcbi.1008991.
</details>

- [Non-redundant TF motif matches genome-wide](https://www.vierstra.org/resources/motif_clustering#downloads) - Clustering of 2179 motif models. Download of hg38/mm10 BED files with coordinates. <details>
    <summary>Paper</summary>
    Vierstra, Jeff, John Lazar, Richard Sandstrom, Jessica Halow, Kristen Lee, Daniel Bates, Morgan Diegel, et al. “Global Reference Mapping of Human Transcription Factor Footprints.” Nature 583, no. 7818 (July 30, 2020): 729–36. https://doi.org/10.1038/s41586-020-2528-x.
</details>

- <a name="logolas">[Logolas](https://github.com/kkdey/Logolas)</a> - R package for Enrichment Depletion Logos (EDLogos) and String Logos. <details>
    <summary>Paper</summary>
    Dey, Kushal K., Dongyue Xie, and Matthew Stephens. “A New Sequence Logo Plot to Highlight Enrichment and Depletion.” BMC Bioinformatics 19, no. 1 (December 10, 2018): 473. https://doi.org/10.1186/s12859-018-2489-3.
</details>

- <a name="gimmemotifs">[gimmemotifs](https://github.com/vanheeringen-lab/gimmemotifs)</a> - framework for TF motif analysis using an ensemble of motif predictors. `maelstrom` tool to detect differential motif activity between multiple different conditions. Includes a manually curated database of motifs. Benchmark of 14 motif detection tools - HOMER, MEME, and BioProspector are among the top performing. Extensive analysis results. [Documentation](https://gimmemotifs.readthedocs.io). [Tweet with updates](https://twitter.com/svheeringen/status/1313778158999666688?s=20) <details>
    <summary>Paper</summary>
    Bruse, Niklas, and Simon J. van Heeringen. “GimmeMotifs: An Analysis Framework for Transcription Factor Motif Analysis.” Preprint, bioRxiv, November 20, 2018. https://doi.org/10.1101/474403.

    van Heeringen, Simon J., and Gert Jan C. Veenstra. “GimmeMotifs: A de Novo Motif Prediction Pipeline for ChIP-Sequencing Experiments.” Bioinformatics 27, no. 2 (January 15, 2011): 270–71. https://doi.org/10.1093/bioinformatics/btq636.
</details>

- <a name="pwmscan">[PWMScan](https://ccg.epfl.ch/pwmtools/pwmscan.php)</a> - web tool for scanning entire genomes with a position-specific weight matrix. Multiple genomes and assemblies hosted on the server. Multiple PWM collections for Eukaryotic DNA (JASPAR, [HOCOMOCO](#hocomoco), [SwissRegulon](#swissregulon), UniPROBE, [CIS-BP](#cisbp), from Jolma, Isakova publications). matrix_scan C program for matching PWMs. Compared with other motif scanning tools (PoSSuMsearch, Patser, RSAT, STORM, HOMER), overlap >99%. Output - [BEDdetail](https://genome.ucsc.edu/FAQ/FAQformat.html#format1.7) format. [Code](https://sourceforge.net/projects/pwmscan/). <details>
    <summary>Paper</summary>
    Ambrosini, Giovanna, Romain Groux, and Philipp Bucher. “PWMScan: A Fast Tool for Scanning Entire Genomes with a Position-Specific Weight Matrix.” Bioinformatics 34, no. 14 (July 15, 2018): 2483–84. https://doi.org/10.1093/bioinformatics/bty127.
</details>

- <a name="marge-homer">[marge](https://robertamezquita.github.io/marge/)</a> - API for HOMER in R for Genomic Analysis using Tidy Conventions, [GitHub](https://github.com/robertamezquita/marge) <details>
    <summary>Paper</summary>
    Amezquita, Robert A. “marge: An API for Analysis of Motifs Using HOMER in R.” Preprint, bioRxiv, January 17, 2018. https://doi.org/10.1101/249268.
</details>

- <a name="motifstack">[motifStack](https://bioconductor.org/packages/motifStack/)</a> - R package for plotting stacked logos for single or multiple DNA, RNA and amino acid sequences. <details>
    <summary>Paper</summary>
    Ou, Jianhong, Scot A Wolfe, Michael H Brodsky, and Lihua Julie Zhu. “motifStack for the Analysis of Transcription Factor Binding Site Evolution.” Nature Methods 15, no. 1 (January 2018): 8–9. https://doi.org/10.1038/nmeth.4555.
</details>

- <a name="rcistarget">[RcisTarget](https://bioconductor.org/packages/RcisTarget/)</a> - R package to identify transcription factor binding motifs enriched on a list of genes or genomic regions. <details>
    <summary>Paper</summary>
    Aibar, Sara, Carmen Bravo González-Blas, Thomas Moerman, Vân Anh Huynh-Thu, Hana Imrichova, Gert Hulselmans, Florian Rambow, et al. “SCENIC: Single-Cell Regulatory Network Inference and Clustering.” Nature Methods 14, no. 11 (November 2017): 1083–86. https://doi.org/10.1038/nmeth.4463.
</details>

- <a name="motifbreakr">[motifbreakR](https://bioconductor.org/packages/motifbreakR/)</a> - R package for predicting the disruptiveness of single nucleotide polymorphisms on TFBSs. SNPs may be a list of rsIDs or a BED file. Includes MotifDB PWMs and others (ENCODE, FactorBook, [HOCOMOCO](#hocomoco), HOMER). <details>
    <summary>Paper</summary>
    Coetzee, Simon G., Gerhard A. Coetzee, and Dennis J. Hazelett. “motifbreakR: An R/Bioconductor Package for Predicting Variant Effects at Transcription Factor Binding Sites.” Bioinformatics 31, no. 23 (December 1, 2015): 3847–49. https://doi.org/10.1093/bioinformatics/btv470.
</details>

- <a name="decod">[DECOD](http://gene.ml.cmu.edu/DECOD/)</a> - Differential motif finder. k-mer-based. <details>
    <summary>Paper</summary>
    Huggins, Peter, Shan Zhong, Idit Shiff, Rachel Beckerman, Oleg Laptenko, Carol Prives, Marcel H. Schulz, Itamar Simon, and Ziv Bar-Joseph. “DECOD: Fast and Accurate Discriminative DNA Motif Finding.” Bioinformatics 27, no. 17 (September 1, 2011): 2361–67. https://doi.org/10.1093/bioinformatics/btr412.
</details>

- <a name="rgadem">[rGADEM](https://bioconductor.org/packages/rGADEM/)</a> - R package for de novo motif discovery. <details>
    <summary>Paper</summary>
    Mercier, Eloi, Arnaud Droit, Leping Li, Gordon Robertson, Xuekui Zhang, and Raphael Gottardo. “An Integrated Pipeline for the Genome-Wide Analysis of Transcription Factor Binding Sites from ChIP-Seq.” PLOS ONE 6, no. 2 (February 16, 2011): e16432. https://doi.org/10.1371/journal.pone.0016432.
</details>

- <a name="homerkit">[homerkit](https://github.com/slowkow/homerkit)</a> - Read HOMER motif analysis output in R.

- <a name="pyjaspar">[pyjaspar](https://github.com/asntech/pyjaspar)</a> - A Pythonic interface to query and access JASPAR transcription factor motifs

### Differential peak detection

- <a name="difftf">[diffTF](https://git.embl.de/grp-zaugg/diffTF)</a> - differential TF activity calculation and integration with RNA-seq data for classification of TFs into activators or repressors. Differential analysis on consensus peaks using permutations or statistics (diffPeaks). Input: BAM, fasta files, RNA-seq counts, external TFBS data ([HOCOMOCO](#hocomoco), JASPAR, [TRRUST](#trrust), or [ReMap](#remap)). Applied to several datasets, including multiomics, recovers known biology, experimental validation. Implemented as a Snakemake pipeline. Singularity, conda installation. [Documentation](https://difftf.readthedocs.io/en/latest/index.html). <details>
    <summary>Paper</summary>
    Berest, Ivan, Christian Arnold, Armando Reyes-Palomares, Giovanni Palla, Kasper Dindler Rasmussen, Holly Giles, Peter-Martin Bruch, et al. “Quantification of Differential Transcription Factor Activity and Multiomics-Based Classification into Activators and Repressors: diffTF.” Cell Reports 29, no. 10 (December 2019): 3147–3159.e12. https://doi.org/10.1016/j.celrep.2019.10.106.
</details>

- <a name="normr">[normR](https://bioconductor.org/packages/normr/)</a> - a Bioconductor R package, data-driven normalization and difference calling approach for ChIP-seq data. Models ChIP and control read counts by a binomial mixture model. One component models the background, the other models the signal. Can work without control. <details>
    <summary>Paper</summary>
    Helmuth, Johannes, Na Li, Laura Arrigoni, Kathrin Gianmoena, Cristina Cadenas, Gilles Gasparoni, Anupam Sinha, et al. “normR: Regime Enrichment Calling for ChIP-Seq Data.” Preprint, bioRxiv, October 20, 2016. https://doi.org/10.1101/082263.
</details>

- <a name="csaw">[csaw](https://bioconductor.org/packages/release/bioc/html/csaw.html)</a> - Detection of differentially bound regions in ChIP-seq data with sliding windows, with methods for normalization and proper FDR control. <details>
    <summary>Paper</summary>
    Lun, Aaron T.L., and Gordon K. Smyth. “csaw: A Bioconductor Package for Differential Binding Analysis of ChIP-Seq Data Using Sliding Windows.” Nucleic Acids Research 44, no. 5 (March 18, 2016): e45. https://doi.org/10.1093/nar/gkv1191.
</details>

- <a name="diffbind">[DiffBind](https://bioconductor.org/packages/release/bioc/html/DiffBind.html)</a> - Differential Binding Analysis of ChIP-Seq Peak Data. <details>
    <summary>Paper</summary>
    Ross-Innes, Caryn S., Rory Stark, Andrew E. Teschendorff, Kelly A. Holmes, H. Raza Ali, Mark J. Dunning, Gordon D. Brown, et al. “Differential Oestrogen Receptor Binding Is Associated with Clinical Outcome in Breast Cancer.” Nature 481, no. 7381 (January 2012): 389–93. https://doi.org/10.1038/nature10730.
</details>

### Enrichment

- <a name="tfeachip">[TFEA.ChIP](https://bioconductor.org/packages/TFEA.ChIP/)</a> - R package for transcription factor enrichment of gene lists (hypergeometric and GSEA) using experimental ChIP-seq datasets (ENCODE, GEO). Tested on known signatures, compared with two PWM-based and ChIP-based, performs comparably or better. <details>
    <summary>Paper</summary>
    Puente-Santamaria, Laura, Wyeth W Wasserman, and Luis del Peso. “TFEA.ChIP: A Tool Kit for Transcription Factor Binding Site Enrichment Analysis Capitalizing on ChIP-Seq Datasets.” Bioinformatics 35, no. 24 (December 15, 2019): 5339–40. https://doi.org/10.1093/bioinformatics/btz573.
</details>

- <a name="chea3">[ChEA3](https://maayanlab.cloud/chea3/)</a> - transcription factor enrichment in gene lists. Six reference libraries of TF regulatory signatures (ARCHS4, ENCODE, GTeX, [ReMap](#remap), Enrichr, Literature). Fisher's exact test. Outperforms VIPER, DoRothEA, [BART](#bart), [TFEA.ChIP](#tfeachip), oPOSSUM, MAGICACT. <details>
    <summary>Paper</summary>
    Keenan, Alexandra B, Denis Torre, Alexander Lachmann, Ariel K Leong, Megan L Wojciechowicz, Vivian Utti, Kathleen M Jagodnik, Eryk Kropiwnicki, Zichen Wang, and Avi Ma’ayan. “ChEA3: Transcription Factor Enrichment Analysis by Orthogonal Omics Integration.” Nucleic Acids Research 47, no. W1 (July 2, 2019): W212–24. https://doi.org/10.1093/nar/gkz446.
</details>

- [UniBind Enrichment Analysis](https://unibind.uio.no/enrichment/), also differential enrichment, based on the [UniBind](#unibind) database. Input - BED file in hg38 version. <a name="lola">[LOLA](https://bioconductor.org/packages/release/bioc/html/LOLA.html)</a> as an enrichment and database engine. <details>
    <summary>Paper</summary>
    Sheffield, Nathan C., and Christoph Bock. “LOLA: Enrichment Analysis for Genomic Region Sets and Regulatory Elements in R and Bioconductor.” Bioinformatics 32, no. 4 (February 15, 2016): 587–89. https://doi.org/10.1093/bioinformatics/btv612.
</details>

### Interpretation

- [Chongzhi Zang lab software page](http://faculty.virginia.edu/zanglab/software.htm)
    - <a name="bart">[BART](http://bartweb.uvasomrc.io/)</a> (Binding Analysis for Regulation of Transcription), a bioinformatics tool for predicting functional transcription factors (TFs) that bind at genomic cis-regulatory regions to regulate gene expression in the human or mouse genomes, given a query gene set or a ChIP-seq dataset as input.
    - <a name="marge">[MARGE](http://cistrome.org/MARGE/)</a> (Model-based Analysis of Regulation of Gene Expression), a comprehensive computational method for inference of cis-regulation of gene expression leveraging public H3K27ac genomic profiles in human or mouse.
    - <a name="mancie">[MANCIE](https://cran.r-project.org/web/packages/MANCIE/index.html)</a> (Matrix Analysis and Normalization by Concordant Information Enhancement), a computational method for high-dimensional genomic data integration.
    - <a name="sicer">[SICER](https://home.gwu.edu/~wpeng/Software.htm)</a> (Spatial-clustering Identification of ChIP-Enriched Regions), a ChIP-Seq data analysis method. <details>
    <summary>Paper</summary>
    Ma, Wenjing, Zhenjia Wang, Yifan Zhang, Neal E Magee, Yayi Feng, Ruoyao Shi, Yang Chen, and Chongzhi Zang. “BARTweb: A Web Server for Transcriptional Regulator Association Analysis.” NAR Genomics and Bioinformatics 3, no. 2 (April 9, 2021): lqab022. https://doi.org/10.1093/nargab/lqab022.

    Wang, Zhenjia, Mete Civelek, Clint L Miller, Nathan C Sheffield, Michael J Guertin, and Chongzhi Zang. “BART: A Transcription Factor Prediction Tool with Query Gene Sets or Epigenomic Profiles.” Bioinformatics 34, no. 16 (August 15, 2018): 2867–69. https://doi.org/10.1093/bioinformatics/bty194.

    Wang, Su, Chongzhi Zang, Tengfei Xiao, Jingyu Fan, Shenglin Mei, Qian Qin, Qiu Wu, et al. “Modeling Cis-Regulation with a Compendium of Genome-Wide Histone H3K27ac Profiles.” Genome Research 26, no. 10 (October 2016): 1417–29. https://doi.org/10.1101/gr.201574.115.

    Zang, Chongzhi, Tao Wang, Ke Deng, Bo Li, Sheng’en Hu, Qian Qin, Tengfei Xiao, et al. “High-Dimensional Genomic Data Bias Correction and Data Integration Using MANCIE.” Nature Communications 7, no. 1 (April 13, 2016): 11305. https://doi.org/10.1038/ncomms11305.

    Zang, Chongzhi, Dustin E. Schones, Chen Zeng, Kairong Cui, Keji Zhao, and Weiqun Peng. “A Clustering Approach for Identification of Enriched Domains from Histone Modification ChIP-Seq Data.” Bioinformatics 25, no. 15 (August 1, 2009): 1952–58. https://doi.org/10.1093/bioinformatics/btp340.
</details>

- <a name="lisa">[Lisa](http://lisa.cistrome.org/)</a> - web server to determine the transcription factors and chromatin regulators that are directly responsible for the perturbation of a differentially expressed gene set (chrom-PR score). Uses public and custom human and mouse DNase-seq and H3K27ac ChIP-seq profiles ([CistromeDB](#cistromedb)). Input: list of differential genes. [GitHub](https://github.com/AllenWLynch/lisa). <details>
    <summary>Paper</summary>
    Qin, Qian, Jingyu Fan, Rongbin Zheng, Changxin Wan, Shenglin Mei, Qiu Wu, Hanfei Sun, et al. “Lisa: Inferring Transcriptional Regulators through Integrative Modeling of Public Chromatin Accessibility and ChIP-Seq Data.” Genome Biology 21, no. 1 (February 7, 2020): 32. https://doi.org/10.1186/s13059-020-1934-6.
</details>

- <a name="cistromego">[Cistrome-GO](http://go.cistrome.org/)</a> - functional enrichment analysis of genes regulated by TFs in human and mouse. Solo mode (ChIP-seq peaks only) or ensemble mode (integrates ChIP-seq peaks and RNA-seq differentially expressed genes). Implementation of BETA method. [MACS2](#macs3) peaks, DESeq2 output. Gene-centric regulatory potential (RP) score (exponentially weighted by distance sum of peaks). Human (hg19/hg38), Mouse (mm9/mm10). <details>
    <summary>Paper</summary>
    Li, Shaojuan, Changxin Wan, Rongbin Zheng, Jingyu Fan, Xin Dong, Clifford A Meyer, and X Shirley Liu. “Cistrome-GO: A Web Server for Functional Enrichment Analysis of Transcription Factor ChIP-Seq Peaks.” Nucleic Acids Research 47, no. W1 (July 2, 2019): W206–11. https://doi.org/10.1093/nar/gkz332.
</details>

- <a name="uropa">[UROPA](http://loosolab.mpi-bn.mpg.de/)</a> - Universal RObust Peak Annotator, a command-line tool intended for genomic region annotation. Definition of overlap/proximity types. [Documentation](https://uropa-manual.readthedocs.io/) <details>
    <summary>Paper</summary>
    Kondili, Maria, Annika Fust, Jens Preussner, Carsten Kuenne, Thomas Braun, and Mario Looso. “UROPA: A Tool for Universal RObust Peak Annotation.” Scientific Reports 7, no. 1 (June 1, 2017): 2593. https://doi.org/10.1038/s41598-017-02464-y.
</details>

### Excludable

- CUT&RUN blacklists for human (hg38) and mouse (mm10) genomes. Different biochemical properties than ChIP-seq; the [SEACR](#seacr) peak caller uses global background. 20 CUT&RUN negative control datasets per human/mouse genome, consistently called artifactual peaks (the highest 0.1% signals in more than 30% of replicates, peaks extended by 1Kb) are assembled into blacklists. Also contain mitochondrial sequences (NUMTs). Tested bowtie2 and bowtie alignment strategies. Cover approximately 0.2% of the genome, removing reads overlapping them increases variability among samples (PCA). Compared with Boyle's [Blacklist](#blacklist)-generated lists. BED coordinates in [supplementary](https://www.biorxiv.org/content/10.1101/2022.11.11.516118v1.supplementary-material). <details>
    <summary>Paper</summary>
    Nordin, Anna, Gianluca Zambanini, Pierfrancesco Pagella, and Claudio Cantù. “The CUT&RUN Suspect List of Problematic Regions of the Genome.” Genome Biology 24, no. 1 (August 10, 2023): 185. https://doi.org/10.1186/s13059-023-03027-3.
</details>

- <a name="greenscreen">[Greenscreen](https://github.com/sklasfeld/GreenscreenProject)</a> - an approach for removing false-positive peaks (ultra-high noise) from ChIP-seq data (also, CUT&RUN) using [MACS2](#macs3) (broadpeak setting, optimized significance threshold and merging distance to match [Blacklist](#blacklist)-created regions). As effective as canonical blacklists, improves true factor binding overlap, improves Standardized Standard Deviation (SSD -> 1), improves replicate correlation structure. Uses as few as three samples, 99.9% overlap with Blacklist-created regions, smaller genomic footprint, same performance as Blacklist-generated. <details>
    <summary>Paper</summary>
    Klasfeld, Samantha, Thomas Roulé, and Doris Wagner. “Greenscreen: A Simple Method to Remove Artifactual Signals and Enrich for True Peaks in Genomic Datasets Including ChIP-Seq Data.” The Plant Cell 34, no. 12 (November 29, 2022): 4795–815. https://doi.org/10.1093/plcell/koac282.
</details>

- [Repetitive centromeric, telomeric and satellite regions known to have low sequencing confidence - blacklisted regions defined by the ENCODE project](http://mitra.stanford.edu/kundaje/akundaje/release/blacklists/hg19-human/wgEncodeHg19ConsensusSignalArtifactRegions.bed.gz) - from Upton et al. <details>
    <summary>Paper</summary>
    Upton, Kristen, Apexa Modi, Khushbu Patel, Nathan M. Kendsersky, Karina L. Conkrite, Robyn T. Sussman, Gregory P. Way, et al. “Epigenomic Profiling of Neuroblastoma Cell Lines.” Scientific Data 7, no. 1 (April 14, 2020): 116. https://doi.org/10.1038/s41597-020-0458-y.
</details>

- <a name="blacklist">[Blacklist](https://github.com/Boyle-Lab/Blacklist)</a> - Application for making ENCODE Blacklists, and links to canonical blacklists. C, C++. <details>
    <summary>Paper</summary>
    Amemiya, Haley M., Anshul Kundaje, and Alan P. Boyle. “The ENCODE Blacklist: Identification of Problematic Regions of the Genome.” Scientific Reports 9, no. 1 (June 27, 2019): 9354. https://doi.org/10.1038/s41598-019-45839-z.
</details>

- <a name="gem">[GEM](https://sourceforge.net/projects/gemlibrary/files/gem-library/)</a> - mappability calculations for each genomic region, accounting for mismatches. Pre-calculated UCSC genome browser tracks for human and mouse. Mappability of genes, both protein-coding and non-protein-coding. RPKUM - unique exons for quantifying gene expression. <details>
    <summary>Paper</summary>
    Derrien, Thomas, Jordi Estellé, Santiago Marco Sola, David G. Knowles, Emanuele Raineri, Roderic Guigó, and Paolo Ribeca. “Fast Computation and Applications of Genome Mappability.” PLOS ONE 7, no. 1 (January 19, 2012): e30377. https://doi.org/10.1371/journal.pone.0030377.
</details>

- [Manually annotated GRCh38 blacklisted regions](https://www.encodeproject.org/files/ENCFF356LFX/) on ENCODE data portal. [Tweet by Anshul Kundaje](https://twitter.com/anshulkundaje/status/1263546023151992832?s=20)

- [UCSC unusual regions on assembly structure](http://genome.ucsc.edu/cgi-bin/hgTables?db=hg19&hgta_group=map&hgta_track=problematic&hgta_table=comments&hgta_doSchema=describe+table+schema), [Tweet](https://twitter.com/GenomeBrowser/status/1260693767125778434?s=20)

## DNase-seq

- DNase-seq analysis guide. Tools for QC, peak calling, analysis, footprint detection, motif analysis, visualization, all-in-one tools ([Table 2](https://academic.oup.com/bib/advance-article/doi/10.1093/bib/bby057/5053117#118754375)) <details>
    <summary>Paper</summary>
    Liu, Yongjing, Liangyu Fu, Kerstin Kaufmann, Dijun Chen, and Ming Chen. “A Practical Guide for DNase-Seq Data Analysis: From Data Management to Common Applications.” Briefings in Bioinformatics 20, no. 5 (September 27, 2019): 1865–77. https://doi.org/10.1093/bib/bby057.
</details>

- <a name="ochrodb">[OCHROdb](https://dhs.ccm.sickkids.ca/)</a> - a database of open chromatin regions (over 1.4M). 828 DNase-I experiments, 194 cell lines, uniformly processed, QC'd, peaks called using [Hotspot](https://www.encodeproject.org/software/hotspot/), regulatory elements clustered across all samples, batch effect corrected, reproducible peaks statistically selected. Data from ENCODE, Roadmap Epigenomics Mapping Consortium (REMC), Blueprint Epigenome and Genomics of Gene Regulation (GGR). Downloadable metadata, curated DHS dataset (full and chromosome-specific, BED format with cell/tissue-specific columns with accessibility values), visualized in JBrowse. <details>
    <summary>Paper</summary>
    Shooshtari, Parisa, Samantha Feng, Viswateja Nelakuditi, Reza Asakereh, Nader Hosseini Naghavi, Justin Foong, Michael Brudno, and Chris Cotsapas. “Developing OCHROdb, a Comprehensive Quality Checked Database of Open Chromatin Regions from Sequencing Data.” Scientific Reports 13, no. 1 (May 18, 2023): 8106. https://doi.org/10.1038/s41598-022-26791-x.
</details>

- DNaseI hypersensitive sites from 733 biosamples (439 cell and tissue types and states). NMF to simplify pattern detection. NMF patterns better explain heritability. Data at ENCODE and [Zenodo](https://zenodo.org/record/3838751), [data browser](https://index.altius.org/). [Twitter](https://twitter.com/nameluem/status/1189916668807376898?s=20), [data download](https://www.meuleman.org/research/dhsindex/) <details>
    <summary>Paper</summary>
    Meuleman, Wouter, Alexander Muratov, Eric Rynes, Jessica Halow, Kristen Lee, Daniel Bates, Morgan Diegel, et al. “Index and Biological Spectrum of Human DNase I Hypersensitive Sites.” Nature 584, no. 7820 (August 13, 2020): 244–51. https://doi.org/10.1038/s41586-020-2559-3.
</details>

## ATAC-seq

- <a name="cpeaks">[cPeaks](https://github.com/MengQiuchen/cPeaks)</a> - Consensus peaks of chromatin accessibility in the human genome from bulk and scATAC-seq datasets. hg19 and hg38. <details>
    <summary>Paper</summary>
    Meng, Qiuchen, Xinze Wu, Wenchang Chen, Yubo Zhao, Chen Li, Zheng Wei, Xiaocheng Zeng, et al. “A Generic Reference Defined by Consensus Peaks for Single-Cell ATAC-Seq Data Analysis.” Nature Communications 17, no. 1 (February 9, 2026): 2522. https://doi.org/10.1038/s41467-026-69461-6.
</details>

- <a name="unmcatac">[UNMC_ATACseq_Tutorial](https://github.com/JRowleyLab/UNMC_ATACseq_Tutorial)</a> - An open-source interactive pipeline tutorial for differential ATAC-seq footprint analysis on the cloud (Google, AWS, Azure) <details>
    <summary>Paper</summary>
    Veerappa, Avinash M, M Jordan Rowley, Angela Maggio, Laura Beaudry, Dale Hawkins, Allen Kim, Sahil Sethi, Paul L Sorgen, and Chittibabu Guda. “CloudATAC: A Cloud-Based Framework for ATAC-Seq Data Analysis.” Briefings in Bioinformatics 25, suppl. 1 (July 23, 2024): bbae090. https://doi.org/10.1093/bib/bbae090.
</details>

- <a name="atacdb">[ATACdb](http://www.licpathway.net/ATACdb)</a> - human chromatin accessibility data, uniformly processed from GEO. Provides (epi)genetic annotations, typical and super-enhancers, transcription factors (TFs), single-nucleotide polymorphisms (SNPs), risk SNPs, eQTLs, LD SNPs, methylations, chromatin interactions and TADs. Inference of TF footprints within chromatin accessibility regions. <details>
    <summary>Paper</summary>
    Wang, Fan, Xuefeng Bai, Yuezhu Wang, Yong Jiang, Bo Ai, Yong Zhang, Yuejuan Liu, et al. “ATACdb: A Comprehensive Human Chromatin Accessibility Database.” Nucleic Acids Research 49, no. D1 (January 8, 2021): D55–D64. https://doi.org/10.1093/nar/gkaa943.
</details>

  <details>
    <summary>Download commands</summary>

  ```bash
  # Accessible chromatin region:  bed
  wget http://www.licpathway.net/ATACdb/download/packages/Accessible_chromatin_region_all.bed
  # TF footprint: txt
  wget http://www.licpathway.net/ATACdb/download/packages/TF_footprint_package.txt
  # Associated gene:  txt
  wget http://www.licpathway.net/ATACdb/download/packages/Associated_gene_package.txt
  # Super-enhancer: bed     csv
  wget http://www.licpathway.net/sedb/download/package/SE_package.bed
  wget http://www.licpathway.net/sedb/download/package/SE_package.csv
  # Typical enhancer: bed     csv
  wget http://www.licpathway.net/sedb/download/package/TE_package.bed
  wget http://www.licpathway.net/sedb/download/package/TE_package.csv
  # eQTL: bed     csv
  wget http://www.licpathway.net/ATACdb/download/packages/eqtl.txt
  wget http://www.licpathway.net/ATACdb/download/packages/eqtl.csv
  ```
  </details>

- ATAC-seq analysis considerations. Considering multiple workflows, settling on [csaw](#csaw)-based. Normalization by library complexity (downsampling) is important. [Workflow](https://github.com/reskejak/ATAC-seq/blob/master/ATACseq_workflow.txt) and [GitHub](https://github.com/reskejak/ATAC-seq) with all scripts. <details>
    <summary>Paper</summary>
    Reske, Jake J., Mike R. Wilson, and Ronald L. Chandler. “ATAC-Seq Normalization Method Can Significantly Affect Differential Accessibility Analysis and Interpretation.” Epigenetics & Chromatin 13, no. 1 (April 22, 2020): 22. https://doi.org/10.1186/s13072-020-00342-y.
</details>

- [awesome-atac-analysis](https://github.com/databio/awesome-atac-analysis) - Awesome ATAC-seq analysis by Nathan Sheffield.

- [Benchmarking ATAC-seq peak calling](https://bigmonty12.github.io/peak-calling-benchmark) by Austin Montgomery

### ATAC-seq pipelines

- <a name="encodeatac">[ENCODE ATAC-seq pipeline](https://github.com/ENCODE-DCC/atac-seq-pipeline)</a> - ATAC-seq and DNase-seq processing pipeline by Anshul Kundaje <details>
    <summary>Paper</summary>
    Hitz, Benjamin C., Jin-Wook Lee, Otto Jolanki, Meenakshi S. Kagda, Keenan Graham, Paul Sud, Idan Gabdank, et al. “The ENCODE Uniform Analysis Pipelines.” Preprint, bioRxiv, April 6, 2023. https://doi.org/10.1101/2023.04.04.535623.
</details>

- <a name="pepatac">[pepatac](https://github.com/databio/pepatac)</a> - A modular, containerized pipeline for ATAC-seq data processing. [Examples and documentation](http://code.databio.org/PEPATAC/) <details>
    <summary>Paper</summary>
    Smith, Jason P, M Ryan Corces, Jin Xu, Vincent P Reuter, Howard Y Chang, and Nathan C Sheffield. “PEPATAC: An Optimized Pipeline for ATAC-Seq Data Analysis with Serial Alignments.” NAR Genomics and Bioinformatics 3, no. 4 (November 23, 2021): lqab101. https://doi.org/10.1093/nargab/lqab101.
</details>

- <a name="tobias">[TOBIAS](https://github.com/loosolab/TOBIAS)</a> (Transcription factor Occupancy prediction By Investigation of ATAC-seq Signal) - transcription factor footprinting framework for ATAC-seq data. Corrects for Tn5 bias (ATACorrect module, Figure 1). Outperforms [HINT-ATAC](#hintatac), PIQ, Wellington, similar or better performance as msCentipede. Validated using paired ATAC-seq and ChIP-seq data. Visualization of aggregated ATAC-seq signals, differential and time course analysis, TF clustering, network building. Input - BAM file, genome FASTA, BED peaks. Output - bigWigs of uncorrected, corrected signals, expected and corrected symbols. Conda, Nextflow implementation. <details>
    <summary>Paper</summary>
    Bentsen, Mette, Philipp Goymann, Hendrik Schultheis, Kathrin Klee, Anastasiia Petrova, René Wiegandt, Annika Fust, et al. “ATAC-Seq Footprinting Unravels Kinetics of Transcription Factor Binding during Zygotic Genome Activation.” Nature Communications 11, no. 1 (August 26, 2020): 4267. https://doi.org/10.1038/s41467-020-18035-1.
</details>

- <a name="nfcoreatacseq">[atacseq](https://github.com/nf-core/atacseq)</a> - nf-core ATAC-seq peak-calling and differential analysis pipeline. <details>
    <summary>Paper</summary>
    Ewels, Philip A., Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso, and Sven Nahnsen. “The nf-core Framework for Community-Curated Bioinformatics Pipelines.” Nature Biotechnology 38, no. 3 (March 2020): 276–78. https://doi.org/10.1038/s41587-020-0439-x.
</details>

- <a name="hmmratac">[HMMRATAC](https://github.com/LiuLabUB/HMMRATAC)</a> - hidden Markov model for ATAC-seq to identify open chromatin regions. Parametric modeling of nucleosome-free regions and three nucleosomal features (mono-, di-, and tri-nucleosomes). First, train on 1000 auto-selected regions, then predict. Tested on "active promoters" and "strong enhancers" chromatin states (positive examples), and "heterochromatin" (negative examples). Compared with [MACS2](#macs3), F-seq. <details>
    <summary>Paper</summary>
    Tarbell, Evan D, and Tao Liu. “HMMRATAC: A Hidden Markov ModeleR for ATAC-Seq.” Nucleic Acids Research 47, no. 16 (September 19, 2019): e91. https://doi.org/10.1093/nar/gkz533.
</details>

- <a name="hintatac">[HINT-ATAC](http://www.regulatory-genomics.org/hint/introduction/)</a> - a footprinting method considering ATAC-seq protocol biases. Uses a position dependency model (PDM) to learn the cleavage preferences (Methods). Compared against three footprinting methods, DNase2TF, PIQ, Wellington. PDMs are crucial for correction of cleavage bias for ATAC-seq for all methods. Also improves correction for DNase-seq data. Comparison of protocols, Omni-ATAC (best performance), Fast-ATAC. Part of [RGT, Regulatory Genomics Toolbox](#rgt). [Tutorial](https://www.regulatory-genomics.org/hint/tutorial-differential-footprints-on-scatac-seq/). <details>
    <summary>Paper</summary>
    Li, Zhijian, Marcel H. Schulz, Thomas Look, Matthias Begemann, Martin Zenke, and Ivan G. Costa. “Identification of Transcription Factor Binding Sites Using ATAC-Seq.” Genome Biology 20, no. 1 (February 26, 2019): 45. https://doi.org/10.1186/s13059-019-1642-2.
</details>

- <a name="atacseqqc">[ATACseqQC](https://bioconductor.org/packages/ATACseqQC/)</a> - R package for ATAC-seq quality control and analysis. QC, preprocessing, read shift, peak calling, motif analysis, enrichment in nucleosome-free regions, plotting (heatmaps, library complexity). [Table 1](https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-018-4559-3/tables/1) - summary of functions. [Additional material](https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-018-4559-3#Sec15) - examples of commands, table of comparison with other pipelines. <details>
    <summary>Paper</summary>
    Ou, Jianhong, Haibo Liu, Jun Yu, Michelle A. Kelliher, Lucio H. Castilla, Nathan D. Lawson, and Lihua Julie Zhu. “ATACseqQC: A Bioconductor Package for Post-Alignment Quality Assessment of ATAC-Seq Data.” BMC Genomics 19, no. 1 (March 1, 2018): 169. https://doi.org/10.1186/s12864-018-4559-3.
</details>

- <a name="atacchippreprocess">[atac_chip_preprocess](https://github.com/ATpoint/atac_chip_preprocess)</a> - Preprocessing workflow for ATAC-seq and ChIP-seq data, Nextflow pipeline.

- ATAC-seq peak calling using [MACS2](#macs3): `macs2 callpeak --nomodel --nolambda --keep-dup all --call-summits -f BAMPE -g hs`

- <a name="atacproc">[ATACProc](https://github.com/ay-lab/ATACProc)</a> - ATAC-seq processing pipeline

## Histone-seq

Homer program ‘findPeaks’ with the style ‘histone’. Peaks within 1 kb were merged into a single peak. Broad peaks in H3K36me3, H3K27me3 and H3K9me3 were called using the Homer program ‘findPeaks’ with the options ‘-region –size 1000 –minDist 2500’. When Homer runs with these options, the initial sets of peaks were 1 kb wide and peaks within 2.5 kb were merged.

- <a name="hmcan">[HMCan and HMCan-diff](https://www.cbrc.kaust.edu.sa/hmcan/)</a> - histone ChIP-seq peak caller (and differential) that accounts for CNV, also for CG bias. Hidden Markov Model to detect peak signal. Control-FREEC to detect CNV in ChIP-seq data. Outperforms others, CCAT second best. <details>
    <summary>Paper</summary>
    Ashoor, Haitham, Caroline Louis-Brennetot, Isabelle Janoueix-Lerosey, Vladimir B. Bajic, and Valentina Boeva. “HMCan-Diff: A Method to Detect Changes in Histone Modifications in Cells with Different Genetic Characteristics.” Nucleic Acids Research 45, no. 8 (May 5, 2017): e58. https://doi.org/10.1093/nar/gkw1319.

    Ashoor, Haitham, Aurélie Hérault, Aurélie Kamoun, François Radvanyi, Vladimir B. Bajic, Emmanuel Barillot, and Valentina Boeva. “HMCan: A Method for Detecting Chromatin Modifications in Cancer Samples Using ChIP-Seq Data.” Bioinformatics 29, no. 23 (December 1, 2013): 2979–86. https://doi.org/10.1093/bioinformatics/btt524.
</details>

### Broad peak analysis

- <a name="epic2">[epic2](https://github.com/biocore-ntnu/epic2)</a> - diffuse ChIP-seq peak caller, an ultraperformant Cython reimplementation of [SICER](#sicer), 30X faster, 1/7 memory use. Focuses on speed, low memory overhead and ease of use. Available on Conda. <details>
    <summary>Paper</summary>
    Stovner, Endre Bakken, and Pål Sætrom. “epic2 Efficiently Finds Diffuse Domains in ChIP-Seq Data.” Bioinformatics 35, no. 21 (November 1, 2019): 4392–93. https://doi.org/10.1093/bioinformatics/btz232.
</details>

- <a name="descan2">[DEScan2](https://bioconductor.org/packages/DEScan2/)</a> - integrated peak and differential caller, R package for broad peak (histone, ATAC, DNase) analysis (peak caller, peak filtering and alignment across replicates, creation of a count matrix). Peak caller uses a moving window and calculates a Poisson likelihood of a peak as compared to a region outside the window. <details>
    <summary>Paper</summary>
    Righelli, Dario, John Koberstein, Nancy Zhang, Claudia Angelini, Lucia Peixoto, and Davide Risso. “Differential Enriched Scan 2 (DEScan2): A Fast Pipeline for Broad Peak Analysis.” Preprint, PeerJ Preprints, November 19, 2018. https://doi.org/10.7287/peerj.preprints.27357v1.
</details>

- <a name="edd">[EDD](https://github.com/CollasLab/edd)</a> (Enriched Domain Detector) - a ChIP-seq peak caller for detection of megabase domains of enrichment. <details>
    <summary>Paper</summary>
    Lund, Eivind, Anja R. Oldenburg, and Philippe Collas. “Enriched Domain Detector: A Program for Detection of Wide Genomic Enrichment Domains Robust against Local Variations.” Nucleic Acids Research 42, no. 11 (June 17, 2014): e92. https://doi.org/10.1093/nar/gku324.
</details>

- <a name="rseg">[RSEG](http://smithlabresearch.org/software/rseg/)</a> - ChIP-seq broad domain analysis, identifies genomic regions and their boundaries marked by diffusive histone modification markers, such as H3K36me3 and H3K27me3. <details>
    <summary>Paper</summary>
    Song, Qiang, and Andrew D. Smith. “Identifying Dispersed Epigenomic Domains from ChIP-Seq Data.” Bioinformatics 27, no. 6 (March 15, 2011): 870–71. https://doi.org/10.1093/bioinformatics/btr030.
</details>

## Technology

- <a name="atacstarrseq">[ATAC-STARR-seq](https://github.com/HodgesGenomicsLab/ATAC-STARR-seq)</a> - updated protocol that combines transposase-accessible chromatin (ATAC-seq) with self-transcribing active regulatory region sequencing (STARR-seq) to selectively assay the regulatory potential of accessible DNA. Includes protocols for plasmid library generation, reporter assay, data analysis (peak-within-peak calling, adapted DESeq2 to normalize reporter RNA read counts to plasmid DNA read counts. Keep duplicates). Agrees with ATAC-seq, much less noisy. [GSE181317](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181317) - data. [GitHub](https://github.com/HodgesGenomicsLab/ATAC-STARR-seq) - computational pipeline. <details>
    <summary>Paper</summary>
    Hansen, Tyler J., and Emily Hodges. “ATAC-STARR-Seq Reveals Transcription Factor–Bound Activators and Silencers within Chromatin-Accessible Regions of the Human Genome.” Genome Research 32, no. 8 (August 2022): 1529–41. https://doi.org/10.1101/gr.276766.122.
</details>

- **CLIP-seq** (cross-linking and immunoprecipitation) technology, detects sites on RNAs bound by a protein. Figure 1 - technology overview, Figure 2 - details of HITS-CLIP/iCLIP/irCLIP/eCLIP/PAR-CLIP/Proximity-CLIP. Computational analysis, Table 3 - peak detection software. Databases ([doRiNA](https://dorina.mdc-berlin.de/), [ENCORI](https://starbase.sysu.edu.cn/), [POSTAR3](http://111.198.139.65/)). <details>
    <summary>Paper</summary>
    Hafner, Markus, Maria Katsantoni, Tino Köster, James Marks, Joyita Mukherjee, Dorothee Staiger, Jernej Ule, and Mihaela Zavolan. “CLIP and Complementary Methods.” Nature Reviews Methods Primers 1, no. 1 (March 4, 2021): 20. https://doi.org/10.1038/s43586-021-00018-1.
</details>

- **STARR-seq** (self-transcribing active regulatory region sequencing) technology for enhancer identification. 3 min [Video](https://youtu.be/1csmHhsnkxE) protocol. Applied to the Drosophila genome. The majority (55.6%) of identified enhancers were located within introns, especially in the first intron (37.2%), and in intergenic regions (22.6%). Many genes appeared to be regulated by several independently functioning enhancers. <details>
    <summary>Paper</summary>
    Arnold, Cosmas D., Daniel Gerlach, Christoph Stelzer, Łukasz M. Boryń, Martina Rath, and Alexander Stark. “Genome-Wide Quantitative Enhancer Activity Maps Identified by STARR-Seq.” Science 339, no. 6123 (March 2013): 1074–77. https://doi.org/10.1126/science.1232542.
</details>

## Machine learning

- <a name="tangermeme">[tangermeme](https://github.com/jmschrei/tangermeme)</a> - Python toolkit for "everything-but-the-model" in genomic deep learning: sequence operations (inserting or shuffling out motifs), attributions, saturation mutagenesis, and extracting cis-regulatory patterns learned by any PyTorch sequence model. <details>
    <summary>Paper</summary>
    Schreiber, Jacob. “Tangermeme: A Toolkit for Understanding Cis-Regulatory Logic Using Deep Learning Models.” Nature Methods 23, no. 11 (November 2026): 2136–40. https://doi.org/10.1038/s41592-026-03254-z.
</details>

- <a name="maxatac">[maxATAC](https://github.com/MiraldiLab/maxATAC)</a> - TFBS prediction from ATAC-seq (bulk and pseudobulk) in any cell type (whole genome, chromosome, or region). Deep dilated convolutional neural networks, bigWig and BED predictions of TFBSs. [Models available for 127 human TFs](https://github.com/MiraldiLab/maxATAC_data) (h5 files). Outperforms baseline (average ChIP-seq signal, motif scanning) for most TFs and cell lines. AUPR is similar to the top performer in the ENCODE-DREAM in vivo TFBS prediction challenge (0.4). OMNI-ATAC-seq data for three cell lines, to be available. ATAC-seq scaling to signal per replicate to 20 million mapped reads (RP20M) and min-max normalized to 99th percentile signals. Python, separate functions for each step (prepare, average, normalize, train, predict, benchmark, peaks, variants). [Tweet 1](https://twitter.com/tareian_it_up/status/1487614524492505090?s=20&t=1dQPuanBrvUUlP_g-Uo9jQ), [Tweet 2](https://twitter.com/EmilyMiraldi/status/1494414950848253953?s=20&t=1dQPuanBrvUUlP_g-Uo9jQ). <details>
    <summary>Paper</summary>
    Cazares, Tareian A., Faiz W. Rizvi, Balaji Iyer, Xiaoting Chen, Michael Kotliar, Anthony T. Bejjani, Joseph A. Wayman, et al. “maxATAC: Genome-Scale Transcription-Factor Binding Prediction from ATAC-Seq with Deep Neural Networks.” PLOS Computational Biology 19, no. 1 (January 31, 2023): e1010863. https://doi.org/10.1371/journal.pcbi.1010863.
</details>

- Segmentation and genome annotation (SAGA) algorithms review. Methods and tools for finding patterns from multiple ChIP-seq, histone-seq, etc. measures (Table 1). Hidden Markov Model (HMM), Dynamic Bayesian Network (DBN) algorithms. HMM intuition, math, solution algorithms. Visualization. Future work, challenges. <details>
    <summary>Paper</summary>
    Libbrecht, Maxwell W., Rachel C. W. Chan, and Michael M. Hoffman. “Segmentation and Genome Annotation Algorithms for Identifying Chromatin State and Other Genomic Patterns.” PLOS Computational Biology 17, no. 10 (October 14, 2021): e1009423. https://doi.org/10.1371/journal.pcbi.1009423.
</details>

- <a name="catchitt">[Catchitt](http://jstacs.de/index.php/Catchitt)</a> - method for predicting TFBSs, a leader of the ENCODE-DREAM challenge. Other methods - table in supplementary. AUPRC to benchmark performance. DNase-seq is the best predictor, RNA-seq and sequence-based features are not informative. Java implementation, predicted peaks for 32 transcription factors in 22 primary cell types and tissues (682 total) BED hg19 files, conservative and relaxed predictions, [download](https://www.synapse.org/#!Synapse:syn11526239/wiki/497341). <details>
    <summary>Paper</summary>
    Keilwagen, Jens, Stefan Posch, and Jan Grau. “Accurate Prediction of Cell Type-Specific Transcription Factor Binding.” Genome Biology 20, no. 1 (January 10, 2019): 9. https://doi.org/10.1186/s13059-018-1614-y.
</details>

## Misc

- Instead of using ENCODE pre-processed p-value or fold-change signal bigWigs, which can obscure base-resolution information, we ingested the raw alignment (BAM) files for individual replicates. These BAM files were converted to base-resolution count bigWig files using the reads_to_bigwig.py script (from the ChromBPNet repository, https://github.com/kundajelab/chrombpnet/blob/master/chrombpnet/helpers/preprocessing/reads_to_bigwig.py), with default parameters. Source: AlphaGenome. <details>
    <summary>Paper</summary>
    Avsec, Žiga, Natasha Latysheva, Jun Cheng, Guido Novati, Kyle R. Taylor, Tom Ward, Clare Bycroft, et al. “Advancing Regulatory Variant Effect Prediction with AlphaGenome.” Nature 649, no. 8099 (January 29, 2026): 1206–18. https://doi.org/10.1038/s41586-025-10014-0.
</details>

- <a name="covtobed">[covtobed](https://github.com/telatin/covtobed)</a> - a tool to generate BED coverage tracks from BAM files. <details>
    <summary>Paper</summary>
    Birolo, Giovanni, and Andrea Telatin. “covtobed: A Simple and Fast Tool to Extract Coverage Tracks from BAM Files.” Journal of Open Source Software 5, no. 47 (March 6, 2020): 2119. https://doi.org/10.21105/joss.02119.
</details>

- [UCSC Genome Browser API](http://genome.ucsc.edu/goldenPath/help/api.html) to retrieve DNA sequence from coordinates.
    - https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrM;start=4321;end=5678
    - https://genome.ucsc.edu/cgi-bin/das/hg19/dna?segment=chr1:4336341,4336599
