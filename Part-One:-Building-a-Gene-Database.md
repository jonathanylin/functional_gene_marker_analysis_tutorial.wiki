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
To build a database, you need a large body of sequences with known taxonomy. If you already have a nicely curated database, you can just use this. Most functional genes do not have well-curated databases, and so you will have to download sequences from a public repository like NCBI.

The **Fungene repository** (http://fungene.cme.msu.edu/) is a great place to start. If your gene of interest is on this site, you can download all of the sequences on this site to use as a starting set. Seed sequences for the ureC gene were recently added, and so I downloaded all of these sequences in March 2018. I also manually searched through NCBI to download ureC sequences from relevant bacterial genomes from the termite gut, and added these (~15) to the set. The final set has 25,337 sequences. It looks like this:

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


