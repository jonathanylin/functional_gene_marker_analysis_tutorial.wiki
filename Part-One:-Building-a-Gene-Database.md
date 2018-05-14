### Assigning taxonomy using functional genes - how does it work?

Before starting, it is helpful to have a (very) brief overview on how taxonomy is assigned to genes. There are generally two methods that one can use to assign microbial taxonomy from genes:

### 1. Homology-Based (BLAST)
The easiest way to taxonomically classify sequences is to use BLAST. BLAST performs a pairwise comparison for each sequence using NCBI's database, and the highest 'match' for each sequence with available information is used to infer taxonomy.

### 2. Hidden Markov Models (HMM) + phylogenetic placement
Hidden Markov Models (HMM) are a common alternative way to align protein sequences. HMMs uses statistical representation to describe groups of related sequences. After making an alignment, phylogenetic methods are used to place sequences on trees for classification.

I am not an expert on these methods. A nice overview of both methods is provided by the authors <a href="https://academic.oup.com/nar/advance-article/doi/10.1093/nar/gky174/4942468">in this paper describing GraftM</a>, the tool that I will be using in this analysis. Also see a nice discussion on GrafM
 <a href="https://www.minot.bio/home/2018/3/28/journal-club-graftm">here</a>.

HMMs + phylogenetic placement of 



There are many tools out there that perform similar tasks, including phylosift (link), metannotate (link)

