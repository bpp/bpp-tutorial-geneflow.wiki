In the next steps, we will perform phylogenetic inference under Maximum likelihood. There are two very popular tools for this task [RAxML-ng](https://github.com/amkozlov/raxml-ng) and [IQtree](https://github.com/iqtree). The two tools are very similar in their core functions and should provide identical results under identical parameters. The team of RAxML has been focusing more on developing techniques for accelerating the likelihood calculation and covering more efficiently the tree space. The team of IQTree has invested in providing a wider variety of substitution models and auxiliary functions to phylogenetic inference. 

We will be using RAxML as the main tool for the tutorial but the equivalent IQtree commands will also be provided throughout the exercise (except when there is no correspondence among the two tools). 

Move into the "phylo" folder:

```bash
cd ../phylo
```

## Basic commands

### Getting help
`--help` option displays the help menu (you can also run RAxML-NG without parameters).

### Data and Model

We have to specify our data and model in all RAxML-NG commands.
`--msa` <FILE> option (required) specifies alignment

RAxML-NG supports alignments in [FASTA](https://en.wikipedia.org/wiki/FASTA_format) and [PHYLIP](https://en.wikipedia.org/wiki/PHYLIP) formats. By default, RAxML-NG will try to automatically detect alignment format based on the file contents. 

`--model` <MODEL> option (required) specifies the model of evolution in the case of analysing a single locus. Examples of possible models are GTR+G for nucleotide data, JTT+G for aa data and BIN for binary data.

Selecting a suitable substitution model is not a straightforward task. The conventional approach involves employing automated model selection methods that maximize the likelihood of a given topology. Despite being a widely adopted practice in phylogenetic inference, some studies challenge this practice and show that for nucleotide data using the most complex model (GTR+G) is expected to be as efficient as using the best fitting model based on model selection ([Abadi et al., 2019](https://www.nature.com/articles/s41467-019-08822-w), [Darriba and Posada, 2015](https://www.biorxiv.org/content/10.1101/023978v2)).

For amino acid data, model selection is even less straightforward given our poor understanding of amino acid exchangeability rules and thus the use of empirical matrices. Recent studies show that automated aa model selection is not necessarily associated with phylogenetic tree accuracy ([Spielman, 2020](https://academic.oup.com/mbe/article/37/7/2110/5810088)) while [Del Amparo and Arenas, 2022](https://academic.oup.com/mbe/article/39/7/msac144/6628884?login=true) showed that using the best fitting aa model leads to more accurate reconstruction of ancestral states. 

Our example sequences represent inter-genus relationships and are relatively divergent. In this case, using GTR+G as our model would be a reasonable option. In an empirical dataset like here we cannot possibly evaluate the effect of the model specification on the resulting phylogeny because we don't know the true relationships. We can however assess some aspects of model selection. 

### Output prefix
`--prefix` <NAME> option (optional) adds prefix to output files.

RAxML-NG will generate several output files. We will use the `--prefix` <NAME> option to avoid overwriting them.

### Checking your data

Use the `--check` command to check/optimize your dataset.

`--check` command checks that the MSA can actually be read and doesn’t contain sites with only undetermined characters or sequences with undetermined characters or duplicate taxon names, etc. etc. If the problems are found, a “cleaned” file is written.

```bash
raxml-ng --check --msa ../filtered-alignments/locus_1.fasta.mafft_filt.txt.nogappy.clean0.keep --model GTR+G --prefix T1
```
This command produces a single log file (T1.raxml.log) that contains the screen output, which inform us that the alignment was successfully parsed.

***

## Running ML search

`--search` conducts a heuristic search for the ML tree

By default, `--search` will perform 20 tree searches using 10 random and 10 parsimony-based starting trees, and pick the best-scoring topology. 

```bash
raxml-ng --msa ../filtered-alignments/locus_1.fasta.mafft_filt.txt.nogappy.clean0.keep --model GTR+G --prefix T2

# IQTree command:
# iqtree -s ../filtered-alignments/locus_1.fasta.mafft_filt.txt.nogappy.clean0.keep -m GTR+G -pre T2iq
```
This run produced seven output files:
1) `T2.raxml.bestTree`: Best-scoring ML tree (strictly bifurcating)
2) `T2.raxml.bestTreeCollapsed`: Multifurcating version of the best-scoring ML tree.for branches with near-zero branch length
3) `T2.raxml.mlTrees`: ML trees for each starting tree
4) `T2.raxml.startTree`: Starting tree(s) used for ML inference
5) `T2.raxml.log`: Screen log
6) `T2.raxml.bestModel`: Optimized model parameters for the best-scoring ML tree
7) `T2.raxml.rba`: Compressed MSA in binary format (RAxML Binary Alignment)


### Check if all the independent tree searches converge to the same topology

```
# First let's find out if we get identical likelihood scores:
grep "ML tree search #" *log
```

The likelihood scores are not all identical.. but are the trees different?
We can compare them with the Robinson Foulds distance:
```
cat T2.raxml.bestTree T2.raxml.mlTrees > mltrees
raxml-ng --rfdist --tree mltrees --prefix RF
```

**Q: What do the RF distances tell us about our phylogeny?**

**Q: Would it be adequate to start from a single tree?**

**Q: Check out the bestTree with seaview or figtree, does it look like an easy or difficult phylogeny to resolve?**

***

### Outgroup rooting

The `--outgroup sp1,sp2,..` option specifies outgroups when drawing a tree

The outgroup can be a single taxon or a list of taxa which form a monophyletic group.

_Please note that outgroup rooting is just a drawing option and will not affect the tree inference process or score in any way!_

In this case, the outgroup is "Mesalina_olivieri_S19" and "Holaspis_guentheri" and if we want to output rooted phylogenies we would run the analysis:

```bash
raxml-ng --msa ../filtered-alignments/locus_1.fasta.mafft_filt.txt.nogappy.clean0.keep --model GTR+G --prefix T3 --outgroup Mesalina_olivieri_S19,Holaspis_guentheri

# IQTree command:
# iqtree -s ../filtered-alignments/locus_1.fasta.mafft_filt.txt.nogappy.clean0.keep -m GTR+G -pre T3iq -o Mesalina_olivieri_S19,Holaspis_guentheri
```
**We will not be using the outgroup option in the rest of the tutorial.**

***

### Running ML search and bootstrap analysis in one step

The `--all` command runs both ML search and bootstrap analysis;

```bash
raxml-ng --all --msa ../filtered-alignments/locus_1.fasta.mafft_filt.txt.nogappy.clean0.keep --model GTR+G --bs-trees 100 -prefix T4

# IQTree command:
# iqtree -s ../filtered-alignments/locus_1.fasta.mafft_filt.txt.nogappy.clean0.keep -m GTR+G -pre T4iq -b 100
```

### Additional output files when also running bootstrap:

1) prefix.raxml.bootstraps: Trees inferred for each bootstrap replicate
2) prefix.raxml.support: Best-scoring ML tree with bootstrap support values

Check your T4.raxml.support file does it seem like a well supported phylogeny?

### Tidy up your folder

```bash 
mkdir T1-T4-tests
mv *raxml* T1-T4-tests
```

### Run the same analysis for all alignments

notice that if you do not specify the `-prefix` option the output files will be named after the locus name. In means that by using the following command our results will be in the "../filtered-alignments" folder!

```bash
#for i in ../filtered-alignments/*keep; do raxml-ng --all --msa $i --model GTR+G --bs-trees 100; done
#mv ../filtered-alignments/*.raxml.* .

# IQTree command:
# for i in ../filtered-alignments/*keep; do iqtree -s $i -m GTR+G -pre T4iq -b 100; done
#mv ../filtered-alignments/*.raxml.* .
```

Running ML with bootstrap for each of the loci serially (i.e., one after the other with a `for loop`) even though fast, will still take a long time. If you have several CPUs available in your computer or server you can use the `parallel` command instead:

```bash
#Store in a file the names of the input files
#ls ../filtered-alignments/*keep > alignment_names.txt

#Execute all the analyses in parallel
#parallel --jobs 36 "raxml-ng --all --msa {} --model GTR+G --bs-trees 100" < alignment_names.txt
#mv ../filtered-alignments/*.raxml.* .
```

Assuming you have a lot of CPUs available, the above `parallel` command will execute 36 of the analyses at the same time. BUT be careful! RAxML-ng optimizes the number of threads to use for each dataset.. if you do not specify the number of threads yourself it might overwhelm your machine. To restrict the number of threads use the options `--threads` and `--workers`:

```
# Execute all the analyses in parallel with a single thread each
#parallel --jobs 36 "raxml-ng --all --msa {} --model GTR+G --bs-trees 100 --threads 1 --workers 1" < alignment_names.txt

#mv ../filtered-alignments/*.raxml.* .
```

!!!**Given that there are many of us and the computational resources are limited for the workshop we will download the data**

```bash
wget -cO - https://github.com/Pas-Kapli/phylophysalia2023/raw/main/first-day/raxml-gene-trees.tar.gz?raw=true > raxml-gene-trees.tar.gz
tar -xvzf raxml-gene-trees.tar.gz
rm raxml-gene-trees.tar.gz
```

Let's now see the average bootstrap support per locus:

```bash
for i in *support; do grep -o ")[0-9][0-9]*:" $i | sed "s/[):]//g" | awk '{ total += $1 } END { print total/NR }' ; done

# IQTree command:
# the same for loop as above but instead of "*support" we would need to use "*contree"
```

**Q: How are the average bootstrap values? Can you imagine the reasons why?**

### Tidy up your folder

```bash
# Create a new directory named "raxml-gene-trees"
mkdir raxml-gene-trees

# Move the raxml output files in the new folder
mv *.raxml.* raxml-gene-trees
```

***

## Model selection & tree inference

With IQtree it is possible to run model selection before the phylogenetic inference. 
In fact, it is the default action of the `IQTree` program if there is no model flag (`-m`) specified in the command.

Let's run it for all our alignments:

```bash
for i in ../filtered-alignments/locus_*keep; do iqtree -s $i; done
mv ../filtered-alignments/*.keep.* .

# Dowload the data if you prefer
# wget -cO - https://github.com/Pas-Kapli/phylophysalia2023/raw/main/first-day/iqtree-gene-trees-modsel1.tar.gz?raw=true > iqtree-gene-trees-modsel1.tar.gz
# tar -xvzf iqtree-gene-trees-modsel1.tar.gz
# rm iqtree-gene-trees-modsel1.tar.gz
```

Check one of the *.log files with a terminal editor nano/pico/vi
```
nano locus_1.fasta.mafft_filt.txt.nogappy.clean0.keep.log
```

**Q: What is the preferred model?**

The default option in iqtree is to compare the likelihood or BIC/AIC scores among different models assuming a parsimony starting tree. The model with the highest BIC score is selected as the best-fitting model. 

Store the best-fitting model for all your loci:

```bash
grep "Best-fit model" *.log | cut -f 3 -d":" | cut -f2 -d" " > modsel1.txt
```

Tidy up

```bash
mkdir iqtree-gene-trees-modsel1
mv *.keep.* iqtree-gene-trees-modsel1
```

Let's now do the model selection but this time using the ML tree that we calculated before and also collect the best-fit models

```bash
for i in `ls  ../filtered-alignments/*keep`; do iqtree -s $i -g iqtree-gene-trees-modsel1/`echo $i | sed "s/..\/filtered-alignments\///g"`.treefile; done

# Dowload the data if you prefer
# wget -cO - https://github.com/Pas-Kapli/phylophysalia2023/raw/main/first-day/iqtree-gene-trees-modsel2.tar.gz?raw=true > iqtree-gene-trees-modsel2.tar.gz
# tar -xvzf iqtree-gene-trees-modsel2.tar.gz
# rm iqtree-gene-trees-modsel2.tar.gz

# Move the files from the "filtered alignments" here
mv ../filtered-alignments/*.keep.* .

# Collect the best-fitting models
grep "Best-fit model" *.log | cut -f 3 -d":" | cut -f2 -d" " > modsel2.txt
```


Finally, let's do the model selection using a random tree:

```bash
# Collect the names of the *log files into the file "file_names.txt"
ls *log > file_names.txt

# Collect the number of taxa per locus that is mentioned in the corresponding log files
for i in `cat file_names.txt`; do grep "Alignment has" $i; done | sed "s/Alignment has //g" | sed "s/ sequences with [0-9]* columns, [0-9]* distinct patterns//g" > number

# Move IQtree files in a new folder
mkdir iqtree-gene-trees-modsel2
mv *.keep.* iqtree-gene-trees-modsel2/

# Create random trees based on the taxa names in each alignment and the number of taxa collected above
for i in `seq 1 36`; do iqtree -s `sed -n "${i}p" file_names.txt ` -r `sed -n "${i}p" number` ran.$i; done

# Run the model selection with the corresponding random starting tree
for i in `seq 1 36`; do iqtree -s `sed -n "${i}p" file_names.txt ` -g ran.$i; done

# Move the files from the "filtered alignments" here
mv ../filtered-alignments/*.keep.* .

# Dowload the data if you prefer
# wget -cO - https://github.com/Pas-Kapli/phylophysalia2023/raw/main/first-day/iqtree-gene-trees-modsel2.tar.gz?raw=true > iqtree-gene-trees-modsel3.tar.gz
# tar -xvzf iqtree-gene-trees-modsel3.tar.gz
# rm iqtree-gene-trees-modsel3.tar.gz

# Collect the best-fitting models
grep "Best-fit model" *.log | cut -f 3 -d":" | cut -f2 -d" " > modsel3.txt

# Move IQtree files in a new folder
mkdir iqtree-gene-trees-modsel3
mv *.keep.* iqtree-gene-trees-modsel3/
```

Compare the best-fitting models from each of the three runs:

```bash 
paste -d" " modsel1.txt modsel2.txt modsel3.txt

# Download the results if you prefer
# wget https://raw.githubusercontent.com/Pas-Kapli/phylophysalia2023/main/first-day/modsel1-2-3.txt
```

**Q: Does the tree used for model selection affect the inference of the best-fitting model?**


[Dataset](https://github.com/Pas-Kapli/phylophysalia2023/wiki/Dataset) | [Alignment](https://github.com/Pas-Kapli/phylophysalia2023/wiki/Alignment) | [Gene-Tree ML Inference](https://github.com/Pas-Kapli/phylophysalia2023/wiki/Gene-tree-Maximum-Likelihood-inference) | [Concatenation ML Inference](https://github.com/Pas-Kapli/phylophysalia2023/wiki/Concatenation%E2%80%90Partitioned-Maximum-Likelihood-inference)
