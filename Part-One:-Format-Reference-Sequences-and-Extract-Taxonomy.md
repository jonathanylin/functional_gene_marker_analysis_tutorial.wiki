## Assigning taxonomy using functional genes - how does it work?

Before starting, it is helpful to have a (very) brief overview on how taxonomy is assigned to functional genes. There are generally two methods that one can use to assign microbial taxonomy from functional genes:

### 1. Homology-Based (BLAST)
The easiest way to taxonomically classify sequences is to use BLAST. BLAST performs a pairwise comparison of each sequence using NCBI's database, and the highest 'match' with available information is used to infer taxonomy.

### 2. Hidden Markov Models (HMM) + phylogenetic placement
Hidden Markov models (HMM) are a common alternative way to align protein sequences. HMMs use statistical representation to describe groups of related sequences. After making an alignment, phylogenetic methods are used to place reads on a tree constructed from reference sequences for classification.

I am not an expert on these methods. A nice overview of both methods is provided by the authors <a href="https://academic.oup.com/nar/advance-article/doi/10.1093/nar/gky174/4942468">in this paper describing GraftM</a>, the tool that I will use in this analysis. Also see a nice discussion on GrafM
 <a href="https://www.minot.bio/home/2018/3/28/journal-club-graftm">here</a>.

#### HMM + phylogenetic placement methods are generally more robust methods to classify sequences for the following reasons:
* **There is a of lot of 'crap' on NCBI** -
NCBI has an ever-increasing number of sequences, and as the database grows, it will affect its speed. There are also many sequences that are not well-characterized, and so it can be difficult to classify microbes from lineages that are poorly represented.
* **Phylogenetic methods** use robust models of evolution, and thus do not rely on E-value cutoff scores and provide more accurate classifications than homology-based methods.

That is why I am going to use **GraftM** (https://github.com/geronimp/graftM), a recently published tool that allows you to build a custom database of gene sequences and then use this database to classify reads.

There are several programs that seem pretty similar to GraftM, including <a href="https://peerj.com/articles/243/">PhyloSift</a> and <a href="https://bmcbiol.biomedcentral.com/articles/10.1186/s12915-015-0195-4">MetAnnotate</a>. I am sticking to GraftM here because I would like to compare my methods to a similar paper that I am following that also used it. However, these other programs might also be worth checking out.

## Some background on the project

The data that I am using for this is a set of ureC gene sequences from the termite gut. UreC encodes the structural subunit of urease, an enzyme that converts urea into ammonia, a highly-usable form of nitrogen (N). Urea is secreted as waste N in the termite gut, and so the bacteria that can potentially recycle this waste product into usable ammonia for re-absorption may be very important for termite nutrition. So, I performed amplicon gene sequencing of the ureC gene in wild and laboratory-reared populations of termites.

## Obtaining reference sequences 
To build a database, you need a large body of sequences with known taxonomy. If you already have a nicely curated database, thats great. Most functional genes do not have well-curated databases, and so you will have to download sequences from a public repository like NCBI.

The **Fungene repository** (http://fungene.cme.msu.edu/) is a great place to start. If your gene of interest is on this site, you can download the sequences from there to use as a starting set. Seed sequences for the ureC gene were recently added, and so I downloaded all of these sequences in March 2018. I also manually searched through NCBI to download ureC sequences from relevant bacterial genomes from the termite gut, and added these (~15) to the set. The final set has 25,337 sequences. It looks like this:

```
>OJW22193  coded_by=63554..65272,organism=Planctomycetales bacterium 71-10,definition=urease subunit alpha
mskisrkqyadlfgptvgdkvrlgdtdlyveierdlrvygdelvcgggktlrdgmgsdnnltqeagcldlvitnvtildpllgvlkadvgirngrivgvgkagnpstmdgvtpglttgtatdaitgehliltaagmdthvhyicpqqawdalsngvttlwgggigptdgtngvtstngpwnlemmlrsveglplnfgfqgkgnasapgplveqlragaagfkihedygttpaairsclsiadeydvsvavhtdtlnesgfvedsiaafdgrtvhtyhsegaggghapdllkvvgqpnilpsstnptlpcgvnsvaelfdmimvchnlnpripsdvafaesrvraetivaesvlhdmgaismigsdsqamgrigenflravqtadamkkargqlpedapgndnfrvlrylakvtlnpcitagisehlgsiapgkmadlvlwepaffgakpkmvlkggfvvwanmgdpnaslptpqpmyyrpmfgafgsalaktcttfvsraaydlnvkekyglqrsvepvsqtrvltkhhmvrnglvpkidvdpqtfavkvdgvhatvtppksislnqlyffc
>AHW62873  coded_by=446857..448584,organism=Corynebacterium glyciniphilum AJ 3170,definition=Urease subunit alpha
mstidrsryteiygpttgdtvtladtcltvriehdyladaygdesvygggkavrdgmaqdptataasgaldtvitgvivldavsgvvkgdvgirdgrivkigkagnpntqdgvdpelvigpgteviagehriltaggvdthihyitpqqaehglangittffgggtgpaegtlgttctpgasgvqfmlraaegmpvntgflgkgsgslpealaeqirggaaglkihedwgatpatirtamdvcdefdvqlaihtdtlneggffestarafkgrpvhtfhsegaggghapdilrvtgmpnvlpastnptlpytvnsveelldmvmvchhlshdipedvafadsrvraetiaaetvlhdlgiisifssdsqamgrvgeswirafqtahhcreqlgeldedagtgadnnrvlryvakmtvnpaiaqgiggyvgsiepgkladlvlwpvdsfaakprlvlrqgriayaqmgdpnaslatpqpvlyrdqfanygtalqstrvtfmsaaaieagvpdqlgltstvlpvagtrdigkkdmvrndrladiavdpdtyevtvdgvaatiapattlplaqkfflf
>CCE11097  coded_by=complement(47922..49643),organism=Bradyrhizobium sp. STM 3843,definition=Urease subunit alpha (Urea amidohydrolase subunit alpha)
matisrqeyvglfgpttgdrirlgdtglfveierdlrggygdeivfgggksmregmgmdnqvtraggapdlvitnvtvidavlgvvkadvgikdgricaigksgnpqtmdrvtpglelglatdaisgshliltaagidthihfispqqaeaalsngtttligggtgpsdgsnattvtsgpgnismmlrafenwplnvgilgkghghgkaalveqieagavgvkchedwgttpavlrsaltvadetdtqvcihtdtlnesgfiddsiaafegrtvhsfhtegsggghapdiikiaglpnvlpsstnptlpyginsqaelydmimvchhlspdipsdvaftesriraetiaaenvlqdlgvismfssdsqamgrigecwlrciqtadamktghgklpedvpgndnfrvlryvakitinpaiahgiadvlgsvevgkiadlvlwepaffgakpkivikngfiswavmgdpnaslptpqptyyrpmfgaygdalaancitfvsgsahaagvkerlglrrqvmpvrnvrkigkhdmvrntgtpkievspetfavtvdgkhatvpplttvslnqkyffs
>AQT38841  coded_by=complement(2342..4315),organism=Streptomyces sp.,definition=UreC2
maqcpdcscchdepkpsdpltraayadrygpttrdcirladtalrikieddwsggpgrsgnemvfgggkviresmgqsivprdpgkarpgkpagdtvavppdtvitgavvldhwgvvkadvairggsivalgkaynpetmdplheegashngigprptdfvigpdteviagkgriltaggidthvhficpdqvhealaagvttligggtgpaegstattvtpgswhidrmfealdgfpvnigllgkgatmskesmldqvdagviglkihedwgatpavikkclevcketgvqlalhadslneagfvqdtidaidgrsihifhvegaggghapdmikmvsepnvlpastnptrpltvntvkehfdmvmvchhlnpkveedlafadsrirpstmaaedilhdlgaisimssdaqamgrigemimrtwqtahvmkarrgfleedqpldkpeaepkskkakdktpsdttppadppvadnrrarryvakytinpalaqgidavvgsvetgkladlvlwepkffgvkphmvikggqiayaqvgdanasiptpqpvlprpmwgatglapgslsynfvteraikngvakgrkltkqfkaitdtravkkadmkensatphvridpdtyevivggakvtdvttfvdgqivdrayvselpmaqryflf
>ODT21216  coded_by=5718..7439,organism=Kaistia sp. SCN 65-12,definition=urease subunit alpha
mtqisrqqyadlygpttgdkirlgntnlyvqieqdlravygdelqygggktlrdgmgsenqltqeagcldlvitnvtvleptlgvvkadvgirngrivglgkagnpstmdgvtpglvtgastdaisgehliltaggmdthvhyispqqvyaalsngittvwgggigpvdgsngvtttngpwnlemmlrsieglpinvgllgkgnstgkgpmieqlhggaagfkvhedygatpsairaclsvaddydvsvavhtdtlnesgyvedtiaafdgrtihtfhsegaggghapdllkvvgqgnvlpsstnptlpcgknsvaelfdmimvchnlnpkipsdvafaesrvrsetivaesvlhdlgaismigsdsqamgrigenflralqtadamkaargqlaedapdhdnfrvlrylakvtinpaltaglaheigsiapgkfadlvlwepaffgakpkmvlkggfvawanmgdpnaslptpqpmyyrpmfgafgsampkssitfvsraayddkigeklglernisavsstrilgkhhmvrndylpnidvnpetfavtidgkhvtvdppksislnqlyffs
```
## Extract and format taxonomic information
Ok, now that I have all of my reference sequences compiled together, I need to extract taxonomic information for each sequence and format it. GraftM has two specific files needed to build a reference database (see here: https://github.com/geronimp/graftM/tree/master/example_data/create).

You need a taxonomy table in the Greengenes format (_these examples were taken from the GraftM github page_):
```
1128285	k__Archaea; p__Euryarchaeota; c__Methanomicrobia; o__Methanosarcinales; f__Methanosarcinaceae; g__Methanosarcina; s__
2107103	k__Bacteria; p__Proteobacteria; c__Alphaproteobacteria; o__Rickettsiales; f__mitochondria; g__Pavlova; s__lutheri
3770699	k__Archaea; p__[Parvarchaeota]; c__[Parvarchaea]; o__WCHD3-30; f__; g__; s__
4391683	k__Bacteria; p__Proteobacteria; c__Alphaproteobacteria; o__Sphingomonadales; f__Sphingomonadaceae; g__; s__
4452949	k__Bacteria; p__Proteobacteria; c__Alphaproteobacteria; o__Rickettsiales; f__mitochondria; g__; s__
4363260	k__Bacteria; p__Cyanobacteria; c__Chloroplast; o__Chlorophyta; f__; g__; s__
3190878	k__Bacteria; p__Proteobacteria; c__Alphaproteobacteria; o__Rickettsiales; f__mitochondria; g__; s__
```
And an OTU table in fasta format with the corresponding NCBI taxon IDs:
```
>229854
GAGTTTGATCCTGGCTCAGATTGAACGCTGGCGGCATGCTTAACACATGCAAGTCGAACGGCAGCATGACTTAGCTTGCTAAGTTGATGGCGAGTGGCGAACGGGTGAGTAACGCGTAGGAATATGCCTTAAAGAGGGGGACAACTTGGGGAAACTCAAGCTAATACCGCATAAACTCTTCGGAGAAAAGCTGGGGACTTTCGAGCCTGGCGCTTTAAGATTAGCCTGCGTCCGATTAGCTAGTTGGTAGGGTAAAGGCCTACCAAGGCGACGATCAGTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGGACAATGGGGGCAACCCTGATCCAGCAATGCCGCGTGTGTGAAGAAGGCCTGAGGGTTGTAAAGCACTTTCAGTGGGGAGGAGGGTTTCCCGGTTAAGAGCTAGGGGCATTGGACGTTACCCACAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCCGCGGTAATACGGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCCGTTAAAANGGTGCCTAAGGTGGTTTGGATNAGTTATGTGTTAAATTCCCTGGCGCCTCCACCCTGGNGCCAGGTCCATANTAAAAACTGTTAAACTCCGAAGTATGGGCACAAGGTAANTTGGAAANTTCCGGTGGTNANCCGNTGAAAATGCGCTTAGAGATNCGGGAAGGGACCACCCCAGTGGGGAAGGCGGCTACCTGGCCTAATAACTGACATTGAGGCACGAAAAGCGTGGGGAGCAACCAGGATTAGATACCCTGGTAGTCCACGCTGTAAACGATGTCAACTAGCTGTNGGTTATATGAATATAATTAGTGGCGAAGCTAACGCGATAAGTTGACCGCCTGGGGAGTACGGTCGCAAGATTAAAACTCAAAGGAATNGACGGGGGCCCGCACAAGCGGTGGAGCATGTGGTTTAATTCGATGCAACGCGAAGAACCTTACCTACCCTTGACATACAGTAAATCTTTCAGAGATGAGAGAGTGCCTTCGGGAATACTGATACAGGTGCTGCATGGCTGTCGTCAGCTCGTGTCGTGAGATGTTGGGTTAAGTCCCGTAACGAGCGCAACCCTTATCTCTAGTTGCCAGCGAGTAATGTCGGGAACTCTAAAGAGACTGCCGGTGACAAACCGGAGGAAGGCGGGGACGACGTCAAGTCATCATGGCCCTTACGGGTAGGGCTACACACGTGCTACAATGGCCGATACAGAGGGGCGCGAAGGAGCGATCTGGAGCAAATCTTATAAAGTCGGTCGTAGTCCGGATTGGAGTCTGCAACTCGACTCCATGAAGTCGGAATCGCTAGTAATCGCGAATCAGCATGTCGCGGTGAATACGTTCCCGGGCCTTGTACACACCGCCCGTCACACCATGGGAGTGGGCTGCACCAGAAGTAGATAGTCTAACCGCAAGGGGGACGTTTACCACGGTGTGGTTCATGACTGGGGTGAAGTCGTAACAAGGTAGCCG
>2107103
TTTTCTTGGATTTGATTCTGGTCCAGAGTAAACGCTTGAGATATGTTGATACATGTTAGTTAAACGTGAATATTTGGTTTTTATGCCAACTTTATTTAAGTAGCGTATAGGTGAGTAATATGCAAGAATCCTACCTTTTAGTTTATGTAGCTCGTAAATTTATAAAAGATTTTTTCGCTAAAAGATGGGCTTGCACAAGATTAGGTTTTTGGTTTGCTAAAAACGTTCCAAGCCTAAGATCTTTAGCCGGCTTTCGTGAGTGACCGGCCACATAGGGACTGAGACAATGCCCTAGCTCCTTTTCTGGAGGCATCAGTACAAAGCATTGGACAATGAACGAAAGTTTGATCCAGTAATATCTCGTGAATGATGAAGGGTTTTTGCTCGTAAATTTCTTTTAGTTGAAAGAAAAAAGATATATTTCAACAGAAAAAATCCTGGCAAATCCTCGTGCCAGCAGCCGCGGTAATACGAGAAGGGTTAGCGTTACTCGAAATTATTGGGCGTAAAGTGCGTGAACAGCTGCTTTTTAAGCTATAGGCAGAAAAATCAAGGGTTAATCTTGTTTTTGTCATAGTTCTGATAAGCTTGAGTTTGGAAGAAGATAATAGAACATTTTATGGAGCGATGAAATGCTATGATATAAAAGAGAATACCAAAAGCGAAGGCAGTTATCTAGTACAAAACTGACGCCTATACGCGAAGGCTTAGGTAGCAAAAAGGATTAGGGACCCTTGTAGTCTAAGCTGTCAACGATGAACACTCGTTTTTGGATCACTTTTTTTCAGAAACTAAGCTAACGCGTTAAGTGTTTCGCCTGGGTACTACGGTCGCAAGACTAAAACTTAAAGAAATTGGCGGGAGTAAAAACAAGCAGTGGAGCGTGTGGTTTAATTCGATAGTACACGCAAATCTTACCATTACTTGACTCAAACATTGAAATGCACTATGTTTATGGTGTTGTTTAAGTATTATTTTACTTATAGATGTGCAGGCGCTGCATGGTTGTCGTCAGTTCGTGTCGTGAGATGTTTGGTTAATTCCCTTAACGAACGTAACCCTCAAAGCATATTCAAAACATTTTGTTTTTTTGTTAAACAGTCGGGGAAACCTGAATGTAGAGGGGTAGACGTCTAAATCTTTATGGCCCTTATGTATTTGGGCTACTCATGCGCTACAATGGGTGTATTCTACAAAAAGACGCAAAAACTCTTCAGTTTGAGCAAAACTTGAAAAGCACCCTCTAGTTCGGATTGAACTCTGGAACTCGAGTTCATAAAGTTGGAATTGCTAGTAATCGTGAGTTAGCGTATCGCGGTGAATCGAAAATTTACTTTGTACATACCGCCCGTCAAGTACTGAAAATTTGTATTGCAAGAAATTTTTGGAGAATTTACTTAACTCTTTTTTTTTTTAAGTTGGCTGTATCAGTCTTTTAAAAACTTTGAGTTAGGTTTTAAGCATCCGAGGGTAAAAGCAACATTTTTTATTGGTATTAAGTCGTAACAAGGTAGCCCTACGGG
>696036
AGAGTTTGATCATGGCTCAGGATGAACGTTGGTAGTATGCCTAACACATGCAAGTCGAGCGGAAAGTAGTAGCAATATTACCTTTAGCGGCGAACGGGTGAGTAATACTTATCTTACCTGCCATTTAGTGGGGGATAAAATTCCGCATATTATGAGTAATCATGAAAGGGCTTTCGGGCTCGCTAATTGATGGGGATAAGTCGTATTAGTTAGTTGGTGGGGTAATGGCCTACCAAGACAATGATGCGTAGCCAGTCTGAGAGGATGAATGGCCACAAAGGAACTGAGACACGGTCCTTACTCCTATTGAGGAGGCAGCAGTGGGGAATATTCTGCAATGGGGGAAACCCTGACAGAGCAATACTACGTGAAGGAGGAAGGTCTACGGATTGTAAACTTCTTTACTTAAATGTACTAACCGCAAGGTTTTGCATTTGAGCAAAAAGCGACGACTAACTATGTGCCAGCAGTCGCGGTAAGACATAGGTCGCGAACGTTATCCGGAATTATTGGGCGTAAAGGATGCGTAGATGGTTCAGTAAGTTACTGGTGGGAAATCGAGGCCTAACCTCGTGGAAGTCAGTAATACTGTTGAACTTGAGTGCAGGAGAGGTTAACGGAACTTCATGTGGAGCGGTAAAATGCGTAGATATATGAAAGAACATCAATATAGCGAAGGCAGTTAACTATTCTGCTACTGACATTGAGGCATGAAAGCGTGGGGAGCAAAACGGATTAGATACCCGTGTAGTCCACGCCCTAAACGATGAGTGCTAGATATTGGGAACTTGATTCTCAGTGTCGCTAGGTAACCCGGTAAGCACTCCGCCTGGGGAGTACGCTCGCAAGAGTGAAACTTAAAGGAATTGACGGGGACTCGCACAAGCAGTGGAGCATGTGGTTTAATCCGATACAACGCGTAGAACCTTACCAAGGCTTGACATGTAAGGTAGCAATACTAAATTAGGGAAACCTAGTTGAATTACACAGGTGCTGCATGGCCGTCGTCAGTTCGTGCCGTGAGGTGTATGGTTAAGTCCTATAACGAACGCAACCCTTGTCCTTAGTTGCCAGCATTCAGTTGGGGACTCTAAGGAGACTGCAAGGCATGTTTATGCATGTCTGAACTGAGTAATCAGGAGGAAGGAAAGGATGACGCCTGGTCGTCATGGCCCTTATGCCTTGGGCGACACACGTGCTACAATGGTTAGTACAAAGGGTCGCCAACCCGCGAGGGGGAGCTAATCTCAAAAAACTAACCGCAGTTCAGATTGGAGGCTGCAACTCGCCTCCATGAAGGTGGAATTGCTAGTAATCGTAAATCAGCCATGTTACGGTGAATACGTTCTCGAGTCTTGTACACACCGCCCGTCAAATCACGAAAGTCGGTAATGCCTAAAACCAGTTGATTAACCCGCAAGGGATACAGCTGACAAGGGTAGGATTGGCAATTGGGGTTAAGTCGTAACAAGGTAGCCGTAG
>3190878
TTAATACATGCGAGTTGAACGTGAATTTTTTAATTAAAATGAAAGTAGCGTACTGGTGAGTAACACGTGAGAATCTACCTTTCAAATCAACATAAAATGTTGAATAAAAGCTTCTAAAGCTATAAAGATATGTTTTCGTTGAAAGATGAGCTTGCGCAAGATTAGGTAGTTGGTAAGGTAACGGCTTACCAAGCCAAAGATCTTTAGCTGGTTTGAGAAAATGATCAGCCACATTGGAACTGAAACACAGTCCAAACGTAATATAACGGCAGCAGTAGGGAATTTTGAACACTGAGCGAAAGCTTGATTCAGCCAAGTATCGTGGATGAAGAAGGCTGTCTTTTGGTCGTAAAATCCATTTATATAGTCACATGAAATGTGTCTTTTATTTCGATAAAAGGAAAGATTATGACTTTCTATTGAAAAGTCCCGGCTAATCTCGTGCCAGCAGCCGCGGTAATACGAGAGGGGCAAACGATGTTTAGCATGATTGGGCGTAAAGAGCTTGTAGATGGTTTCTTTTAATTTTATATAAAAGCTCTAAGCTTAACTTTGATTATATATAAAGGAAAGATAACTTGAGTTATGGAAAGGAAAGTAGAATTCTTGGAGGAGAGGTAGAATTTGGTGATATCAAGAGGAATTCCAAAAGCGAAGGCAGCTTTCTTGCCATATACTGACATTGAAGGGCGAAAGCGTGGGTAGCGACAGGGATTAGATACCCCATTAGTCCACGCCGTCAACGATGACCTTTATTTATTGGTTTCTCTTAAAATAAATAAATTATTTTTTAGTTTGATCAGTGAAACAGTTAACGCGTTAAAAGGTCCGCCTGAGGAGTACGATCGCAAGATTAAAACTCAAAAGAATAGACGGGAGCGTTCACAAGTGGTGGAGCATGAAGTTTAATGCGATACAACACGCAAAACCTTACCATTTTTTGATATTTTACTTATCAGTTATTTCTCATGAAATAATGTTTTTTACTAAAGTAAAAATTTGTTTGTATAACAGGCGTTGCATGGCTGTCGTAAGTTCGTACTGTGAAGTGTTGGATTAATTTCCTTAACGAACGTAACCCCTTGGTTTTGTTAAAACTAAAATCTACCGCTAGTCATAAACTAGAGGAAGGGAGGGATCACGTCAAGTCCTCATGACCCTTATAAAATGGGCTACGCTTTTCGTGCTACAATGATAAATACAATAAGAAGCAATAACGAAAGTTGGAGCAAATCTATAAAATTTATCTCAGTTCAGATTGTTCTCTGCAATTCGAGAACATGAAGATGGAATCACTAGTAATCGTAGATCAGCATGCTACGGTGAATATGTAATTACGCTCTGTACTCACAGCCCGTCACACAATGGAAGTAAAATGTATCGGAAATTTGTCAAATATTGTTAGATTTTCTTTTTTAAATTTATTGAATAAATTATTTTAATTAATATCTTTCAACTAAATGGGAACTGATGATATGTTTCATGACTGTTGTGAAGTCGTAACAAGGTAGCGCTAGCGGAAGCTGGTGCTGGAT
```

Some of this information is already available in our compiled reference sequences file. I just need to manipulate it a little bit.

The first thing I can do is to make the required OTU table by extracting the relevant information from our reference sequences file. Notice that each line of the reference sequence file beginning with ">" starts with **the accession number followed by a space**. I can use this to sort out the accession number from the remaining 'junk' in the first line:

I called my reference sequences file "Urec_reference_sequences_combined.fasta" and ran the following on the command line:
```
grep -A 1 ">" Urec_reference_sequences_combined.fasta | cut -d " " -f 1 | sed '/^--$/d' > Urec_sequences_FINAL.fa
``` 
This searches for strings starting with ">" and removes everything else from the first line following a space (" "). The "-A 1" also saves the first line following the ">" which conveniently is the amino acid sequence we need for each sample. The result ("Urec_sequences_FINAL.fa") looks like this:

```
>OJW22193
mskisrkqyadlfgptvgdkvrlgdtdlyveierdlrvygdelvcgggktlrdgmgsdnnltqeagcldlvitnvtildpllgvlkadvgirngrivgvgkagnpstmdgvtpglttgtatdaitgehliltaagmdthvhyicpqqawdalsngvttlwgggigptdgtngvtstngpwnlemmlrsveglplnfgfqgkgnasapgplveqlragaagfkihedygttpaairsclsiadeydvsvavhtdtlnesgfvedsiaafdgrtvhtyhsegaggghapdllkvvgqpnilpsstnptlpcgvnsvaelfdmimvchnlnpripsdvafaesrvraetivaesvlhdmgaismigsdsqamgrigenflravqtadamkkargqlpedapgndnfrvlrylakvtlnpcitagisehlgsiapgkmadlvlwepaffgakpkmvlkggfvvwanmgdpnaslptpqpmyyrpmfgafgsalaktcttfvsraaydlnvkekyglqrsvepvsqtrvltkhhmvrnglvpkidvdpqtfavkvdgvhatvtppksislnqlyffc
>AHW62873
mstidrsryteiygpttgdtvtladtcltvriehdyladaygdesvygggkavrdgmaqdptataasgaldtvitgvivldavsgvvkgdvgirdgrivkigkagnpntqdgvdpelvigpgteviagehriltaggvdthihyitpqqaehglangittffgggtgpaegtlgttctpgasgvqfmlraaegmpvntgflgkgsgslpealaeqirggaaglkihedwgatpatirtamdvcdefdvqlaihtdtlneggffestarafkgrpvhtfhsegaggghapdilrvtgmpnvlpastnptlpytvnsveelldmvmvchhlshdipedvafadsrvraetiaaetvlhdlgiisifssdsqamgrvgeswirafqtahhcreqlgeldedagtgadnnrvlryvakmtvnpaiaqgiggyvgsiepgkladlvlwpvdsfaakprlvlrqgriayaqmgdpnaslatpqpvlyrdqfanygtalqstrvtfmsaaaieagvpdqlgltstvlpvagtrdigkkdmvrndrladiavdpdtyevtvdgvaatiapattlplaqkfflf
>CCE11097
matisrqeyvglfgpttgdrirlgdtglfveierdlrggygdeivfgggksmregmgmdnqvtraggapdlvitnvtvidavlgvvkadvgikdgricaigksgnpqtmdrvtpglelglatdaisgshliltaagidthihfispqqaeaalsngtttligggtgpsdgsnattvtsgpgnismmlrafenwplnvgilgkghghgkaalveqieagavgvkchedwgttpavlrsaltvadetdtqvcihtdtlnesgfiddsiaafegrtvhsfhtegsggghapdiikiaglpnvlpsstnptlpyginsqaelydmimvchhlspdipsdvaftesriraetiaaenvlqdlgvismfssdsqamgrigecwlrciqtadamktghgklpedvpgndnfrvlryvakitinpaiahgiadvlgsvevgkiadlvlwepaffgakpkivikngfiswavmgdpnaslptpqptyyrpmfgaygdalaancitfvsgsahaagvkerlglrrqvmpvrnvrkigkhdmvrntgtpkievspetfavtvdgkhatvpplttvslnqkyffs

```

Next, to get the taxonomic information, I need to start from a blank slate. So I will extract just the accession numbers from the reference sequences file and remove the ">" signs:

```
grep ">" Urec_reference_sequences_combined.fasta | cut -d " " -f 1 | tr -d ">" > Urec_accession_numbers.txt
```

The resulting accession numbers file ("Urec_accession_numbers.txt") looks like this:

```
OJW22193
AHW62873
CCE11097
AQT38841
ODT21216
```


Now that I have just the accession numbers for each sequence, I need to extract, format, and taxonomic information for each sequence. There are many ways to do this, but I am going to do all of the next steps using R in Rstudio. The biggest reason for this is because I want to take advantage of a neat R package called **Taxize** (https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3901538/) to extract and add taxonomic information. I am also the more comfortable with using R right now, and I like that you can easily view data frames in Rstudio.

I am going to open Rstudio and do the following. _Be sure to install taxize from the CRAN repository first_:

```
library(taxize)
library(stringr)

setwd("/home/rodrigues-lab/Desktop/Termite_Urec_Project/Urec_taxonomy")
a_num <- read.table("Urec_accession_numbers.txt")
```

I loaded the packages, set the working directory, and read my accession numbers file as a dataframe called "a_num". This dataframe is pretty empty right now - just one column and with 25,337 rows (1 for each sequence). I will add the following columns to the dataframe:

```
a_num$entrez_ID <- NA
a_num$kingdom <- NA
a_num$phylum <- NA
a_num$class <- NA
a_num$order <- NA
a_num$family <- NA
a_num$genus <- NA
a_num$species <- NA

head(a_num)
        V1 entrez_ID kingdom phylum class order family genus species
1 OJW22193        NA      NA     NA    NA    NA     NA    NA      NA
2 AHW62873        NA      NA     NA    NA    NA     NA    NA      NA
3 CCE11097        NA      NA     NA    NA    NA     NA    NA      NA
4 AQT38841        NA      NA     NA    NA    NA     NA    NA      NA
5 ODT21216        NA      NA     NA    NA    NA     NA    NA      NA
6 KRA46111        NA      NA     NA    NA    NA     NA    NA      NA
```

This dataframe with empty colums is where I will begin filling in with taxonomic information for each sample. Taxize has a lot of cool functions, including the **genbank2uid() function that retrieves the NCBI taxon ID ("entrez_ID") for given an accession number**. There is a lot of metadata associated with each taxon ID online, including the taxonomic ranks for each sequence. I first start by using this loop to find and add the taxon ID for each sample below:

```
for (i in a_num$V1) {
  try(entrezID <- genbank2uid(id = i))
  a_num$entrez_ID[which(a_num$V1 == i)] = entrezID[1][1][[1]]
  }
```

A potential bottleneck is that this step takes a very long time. **It took ~ 3 hours to iterate through 25,000 sequences, due to the fact that it takes a 1-5 seconds to individually retrieve each NCBI taxon ID**. _So, there may be ways to make this process more efficient in the future_. However, it did work nicely:

```
head(a_num)
        V1 entrez_ID kingdom phylum class order family genus species
1 OJW22193   1895807      NA     NA    NA    NA     NA    NA      NA
2 AHW62873   1404245      NA     NA    NA    NA     NA    NA      NA
3 CCE11097    551947      NA     NA    NA    NA     NA    NA      NA
4 AQT38841      1931      NA     NA    NA    NA     NA    NA      NA
5 ODT21216   1660103      NA     NA    NA    NA     NA    NA      NA
6 KRA46111   1736573      NA     NA    NA    NA     NA    NA      NA
```

Next, I will use the **classification() command in Taxize to retrieve taxonomic information**. The basic premise is that I can save each classification as an object and add the taxa ranks to each column in the dataframe. I run this loop:

```
for (i in a_num$entrez_ID) {
  taxa <- classification(i, db = "ncbi")
  split <- str_split_fixed(taxa[[i]]$name[which(taxa[[i]]$rank == "species")], " ", n = 2)
  a_num$kingdom[which(a_num$entrez_ID == i)] = paste("k__", taxa[[i]]$name[which(taxa[[i]]$rank == "superkingdom")], sep = "")
  a_num$phylum[which(a_num$entrez_ID == i)] = paste("p__", taxa[[i]]$name[which(taxa[[i]]$rank == "phylum")], sep = "")
  a_num$class[which(a_num$entrez_ID == i)] = paste("c__", taxa[[i]]$name[which(taxa[[i]]$rank == "class")], sep = "")
  a_num$order[which(a_num$entrez_ID == i)] = paste("o__", taxa[[i]]$name[which(taxa[[i]]$rank == "order")], sep = "")
  a_num$family[which(a_num$entrez_ID == i)] = paste("f__", taxa[[i]]$name[which(taxa[[i]]$rank == "family")], sep = "")
  a_num$genus[which(a_num$entrez_ID == i)] = paste("g__", taxa[[i]]$name[which(taxa[[i]]$rank == "genus")], sep = "")
  a_num$species[which(a_num$entrez_ID == i)] = paste("s__", split[,2], sep = "")
  }
```
The result looks like this:
```
KGW76064	k__Bacteria; p__Proteobacteria; c__Betaproteobacteria; o__Burkholderiales; f__Burkholderiaceae; g__Burkholderia; s__pseudomallei group
CPF11816	k__Bacteria; p__Proteobacteria; c__Betaproteobacteria; o__Burkholderiales; f__Burkholderiaceae; g__Burkholderia; s__pseudomallei group
CPF07994	k__Bacteria; p__Proteobacteria; c__Betaproteobacteria; o__Burkholderiales; f__Burkholderiaceae; g__Burkholderia; s__pseudomallei group
KTC02872	k__Bacteria; p__Proteobacteria; c__Gammaproteobacteria; o__Pseudomonadales; f__Pseudomonadaceae; g__Pseudomonas; s__Pseudomonas syringae group
SDO74913	k__Bacteria; p__Proteobacteria; c__Betaproteobacteria; o__Burkholderiales; f__Burkholderiaceae; g__Ralstonia; s__Ralstonia sp. 25mfcol4.1
AMW86138	k__Bacteria; p__Proteobacteria; c__Gammaproteobacteria; o__Pseudomonadales; f__Pseudomonadaceae; g__Pseudomonas; s__Pseudomonas yamanorum
BAK76849	k__Bacteria; p__Proteobacteria; c__Betaproteobacteria; o__Neisseriales; f__Chromobacteriaceae; g__Pseudogulbenkiania; s__Pseudogulbenkiania sp. NH8B
KGV89251	k__Bacteria; p__Proteobacteria; c__Betaproteobacteria; o__Burkholderiales; f__Burkholderiaceae; g__Burkholderia; s__pseudomallei group
KPY33978	k__Bacteria; p__Proteobacteria; c__Gammaproteobacteria; o__Pseudomonadales; f__Pseudomonadaceae; g__Pseudomonas; s__Pseudomonas syringae group
```
Voila! It looks great! One thing to note is that this step also takes some time. While the classification() command works a bit faster, it still took ~ 1.5 hours to iterate through 25,000 sequences. The loop that I wrote above could also be improved to be more efficient. For example, because there is a lot of redundancy in the dataset (identical taxon ID's), every time the script extracts a taxa string, it will paste it to every line in the data frame with the same taxon ID. So an immediate area for improvement could be to add an if statement to the loop that will stop the process once all taxa ranks have been filled (rather than to continue iterating through every single line). This will probably speed up the process considerably.

## Database creation
Now that we have our two files formatted correctly, we can now move on and create our gene database using graftM. Lets go to <a href="https://github.com/jonathanylin/functional_gene_marker_analysis_tutorial/wiki/Part-Two:-Build-Gene-Database">Part Two</a>.