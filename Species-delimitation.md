We will use HHSD for species delimitation on a simulated dataset.

### Installation

`hhsd` is a pipeline for hierarchical heuristic species delimitation using genomic sequence data under the muiltispecies coalescent model.

```bash
git clone http://github.com/abacus-gene/hhsd
cd hhsd

# create a python virtual environment and use it
python3 -m venv $HOME/hhsd
source $HOME/hhsd/bin/activate

# install
pip install .

# run:
hhsd
```
**Note:** We need to run the command
```bash
source $HOME/hhsd/bin/activate
```bash
every time we open a new terminal, or alternatively add it to `.bashrc`

### Dataset
We will use the following simulated dataset for the purpose of this tutorial.

```bash
# create directory for the practical
mkdir -p hhsd-practical
cd hhsd-practical

# download and extract
wget https://github.com/bpp/bpp-tutorial-geneflow/raw/refs/heads/main/data/xabcd-data.tar.gz
tar zxvf xabcd-data.tar.gz
```

![alt](https://raw.githubusercontent.com/bpp/bpp-tutorial-geneflow/main/figs/xabcd.png)

In panel (a) we have an isolation-by-distance model in which populations A,B,C, and D represent geographical populations of the same species, while population X is a distinct species that split from and remains in complete isolation with population A.
The model was used to simulate multilocus sequence data. The parameters used are:
$\tau_{XABCD} = 0.04$, $\tau_{XABC} = 0.03$, $\tau_{XAB} = 0.02$, and $\tau_{XA} = 0.01$ for divergence times, and $\theta = 0.01$ for all populations, with $M=Nm=2$ between any 2 adjacent populations of the species ABCD.

Panel (b) shows an incorrect species delimitation and phylogeny produced in Bayesian model selection using BPP under the MSC model assuming no gene flow, with every node receiving 100% posterior support.

Panel (c) shows the output from the HHSD pipeline applying the **merge algorithm** under the MSC model to the simulated data. The species tree of panel (b) is used as the guide tree (initial delimitation). A merge is accepted if either $gdi_A$ or $gdi_B$ is $< 0.2$. The algorithm recognizes 2 species: X and ABCD.

Panel (d) shows the output from the **split algorithm**. A split is accepted if both $gdi_A$ and $gdi_B$ are $>0.5$ and at least one of them is $>0.7$. The algorithm infers 1 species (XABCD).

### Merge algorithm

The merge algorithm is used to establish an empirical maximum bound for the number of species.

```bash
hhsd --cfile simulated_merge_analysis.txt
```

Compare the output of the program with the following output:
```
< Checking control file arguments... >
 
filepath for output direcectory inferred to be:
        /home/xflouris/GIT/hhsd/examples/simulated_xabcd/res_sim_merge
filepath for seqfile inferred to be:
        /home/xflouris/GIT/hhsd/examples/simulated_xabcd/sequences.txt
filepath for Imapfile inferred to be:
        /home/xflouris/GIT/hhsd/examples/simulated_xabcd/starting_imap.txt
 
 
< Analysis started >
 
> Starting state of merge analysis
 
Number of species in starting delimitation:  5
'X', 'A', 'B', 'C', 'D'
 
   /-X
  |
--|      /-A
  |   /-|
  |  |   \-B
   \-|
     |   /-C
      \-|
         \-D
 
<<< Iteration 1 >>>
 
> Finished BPP run                             
 
> Estimated tau and theta parameters:
 
          theta  2.5% HPD  97.5% HPD       tau  2.5% HPD  97.5% HPD
X      0.009861  0.008557   0.011247                               
A      0.013857  0.006546   0.022701                               
B      0.020490  0.008039   0.037940                               
C      0.021628  0.007307   0.040693                               
D      0.026472  0.008322   0.052707                               
XABCD  0.036778  0.032467   0.041222  0.010169  0.009402   0.010927
ABCD   0.043263  0.039679   0.046988  0.000685  0.000537   0.000826
AB     0.012888  0.006416   0.019730  0.000336  0.000172   0.000498
CD     0.020391  0.008676   0.032593  0.000297  0.000095   0.000493
                                                                                                  
> Proposal results:
 
node 1  GDI 1  2.5% HPD  97.5% HPD node 2  GDI 2  2.5% HPD  97.5% HPD  merge accepted?
     A   0.05      0.02       0.08      B   0.04      0.01       0.06             True
     C   0.03      0.01       0.05      D   0.03      0.00       0.05             True
 
Number of species after iteration 1:  3
'X', 'AB', 'CD'
 
   /-X
--|
  |   /-AB
   \-|
      \-CD
 
<<< Iteration 2 >>>
 
> Finished BPP run                             
 
> Estimated tau and theta parameters:
 
          theta  2.5% HPD  97.5% HPD       tau  2.5% HPD  97.5% HPD
X      0.009867  0.008533   0.011227                               
AB     0.019410  0.014721   0.024317                               
CD     0.028544  0.020744   0.036846                               
XABCD  0.036795  0.032381   0.041186  0.010181  0.009446    0.01094
ABCD   0.042878  0.039300   0.046532  0.000689  0.000531    0.00085
                                                                                                  
> Proposal results:
 
node 1  GDI 1  2.5% HPD  97.5% HPD node 2  GDI 2  2.5% HPD  97.5% HPD  merge accepted?
    AB   0.07      0.05       0.08     CD   0.05      0.03       0.06             True
 
Number of species after iteration 2:  2
'X', 'ABCD'
 
   /-X
--|
   \-ABCD
 
<<< Iteration 3 >>>
 
> Finished BPP run                             
 
> Estimated tau and theta parameters:
 
          theta  2.5% HPD  97.5% HPD       tau  2.5% HPD  97.5% HPD
X      0.009878  0.008545   0.011248                               
ABCD   0.044190  0.041126   0.047163                               
XABCD  0.036586  0.032283   0.040968  0.010236  0.009497   0.010988
                                                                                                  
> Proposal results:
 
node 1  GDI 1  2.5% HPD  97.5% HPD node 2  GDI 2  2.5% HPD  97.5% HPD  merge accepted?
     X   0.87      0.84       0.91   ABCD   0.37      0.34        0.4            False
 
Number of species after iteration 3:  2
'X', 'ABCD'
 
   /-X
--|
   \-ABCD
 
All modifications rejected. Final delimitation reached.
Quitting hhsd
```

### Split algorithm

The split algorithm is used to establish an empirical minimu bound for the number of species.

```bash
hhsd --cfile simulated_split_analysis.txt
```

Compare the output of the program with the following output:

```
< Checking control file arguments... >
 
filepath for output direcectory inferred to be:
        /home/xflouris/GIT/hhsd/examples/simulated_xabcd/res_sim_split
filepath for seqfile inferred to be:
        /home/xflouris/GIT/hhsd/examples/simulated_xabcd/sequences.txt
filepath for Imapfile inferred to be:
        /home/xflouris/GIT/hhsd/examples/simulated_xabcd/starting_imap.txt
 
 
< Analysis started >
 
> Starting state of split analysis
 
Number of species in starting delimitation:  1
'XABCD'
 
--XABCD
 
<<< Iteration 1 >>>
 
> Finished BPP run                             
 
> Estimated tau and theta parameters:
 
          theta  2.5% HPD  97.5% HPD       tau  2.5% HPD  97.5% HPD
X      0.009893  0.008555   0.011254                               
ABCD   0.044186  0.041158   0.047182                               
XABCD  0.036549  0.032354   0.041046  0.010257  0.009491   0.011007
                                                                                                  
> Proposal results:
 
node 1  GDI 1  2.5% HPD  97.5% HPD node 2  GDI 2  2.5% HPD  97.5% HPD  split accepted?
     X   0.87      0.84       0.91   ABCD   0.37      0.35        0.4            False
 
Number of species after iteration 1:  1
'XABCD'
 
--XABCD
 
All modifications rejected. Final delimitation reached.
Quitting hhsd
```


You can also check the [BPP tutorial on species delimitation](https://github.com/bpp/bpp-tutorial/wiki).