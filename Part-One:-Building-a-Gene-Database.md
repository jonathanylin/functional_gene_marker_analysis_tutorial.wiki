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

That is why I am going to use **GraftM** (https://github.com/geronimp/graftM), a recently published tool that allows you to build a custom database of gene sequences, and then use this to classify reads from your dataset. My understanding is that GraftM is essentially uses the same process for classifying 16S sequences, but is adapted to classify protein sequences (e.g. using HMMs) from metagenomes.

There seem to be several programs that are pretty similar, including <a href="https://peerj.com/articles/243/">PhyloSift</a> and <a href="https://bmcbiol.biomedcentral.com/articles/10.1186/s12915-015-0195-4">MetAnnotate</a>. I am sticking to GraftM because I would like to compare my methods to a similar paper that I am following. However, these other programs are maybe worth checking out at another point.

Phylosift and metAnnotate.
## Some background on the project





There are many tools out there that perform similar tasks, including PhyloSift (link), MetAnnotate (link)

