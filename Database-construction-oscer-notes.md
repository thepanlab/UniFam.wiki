The page collects notes from constructing the unifam database on oscer at OU.

## Environment setup

```bash
# module load ...
# module load
# the directory containing all the tools (executables) and their versions
# the directory containing the data, including input, intermediate, and output data
/work/omicsbio/lizhang12/database_build
```

## Construct the Database

### Step1 ###
Download all the protein sequences from UniProt, and their annotation files in flat format. Click [here](http://www.uniprot.org/downloads) for link to the download page.

_What files are downloaded? Show an excerpt of their content_

### Step2 ###
Sort all protein sequences by their sequence lengths in decreasing order, and cluster them with the following criteria: pairwise identity >= **80%**, and shorter protein is at least **80%** as long as the longer protein.

We set the minimum sequence length to 30, which means proteins shorter than **30** amino acids won't be considered or clustered. We also filter out sequences longer than **5000** so that HMMER commands do not use too much memory (roughly within 1G). The clustering is done with *usearch* and the result is saved in the UC (USEARCH cluster) format. The description of the file can be found here:  [http://www.drive5.com/usearch/manual/opt_uc.html](http://www.drive5.com/usearch/manual/opt_uc.html)

_Please include the run time of each step, if it's run with job scheduling system, what's the job script?_

```bash
# you need the 64 bit version of usearch to do large jobs that require a lot of memory

usearch64 -sortbylength uniprot.fasta -output uniprot_sorted.fasta -minseqlength 30
usearch64 -cluster_smallmem uniprot_sorted.fasta -id .80 -uc uniprot_nomsa.uc -minsl 0.8
```

### Step3 ###
Generate the group files from the \*.uc file. Optionally one can also generate a count file that storing the group sizes. 

_JJ is working on re-writing parse\_uc.py_
_What's the current run time for the command?_

```bash
python parse_uc.py --count -c all_cluster.count -g all_cluster.group uniprot_nomsa.uc
```

This will generate two group files: group_gs and group_sg. First one has "groupID seqIDs" as columns and second one has "seqID groupID" as columns.

### Step4 ###
Extract groups that have at least one sequence from SwissProt since we rely on the annotations from SwissProt to annotate the protein clusters. If the long protein sequences were not filtered out earlier, a cutoff can be specified here to only extract groups and corresponding sequences shorter than the cutoff length.

```bash
python pull_uniprot.py -i all_cluster.group_sg -o sprot_cluster.group_sg -c 5000
```

### Step5 ###
First convert SwissProt annotation flat file into a tab delimited file. Then generate the tab delimited annotation file for the groups with SwissProt proteins.(As of 2015, 274,605 clusters contain SwissProt proteins) 

```bash
extractSwiss.pl -i uniprot_sprot.dat
python annotation.py -t swissTable.txt -g swiss_cluster.group_sg -o swiss_group_annot.tab -v
```

### Step 6 ###
Split the fasta file with all Uniprot protein sequences into smaller chunks according to the group membership of the proteins. These files will be used as input for MSA with mafft, and to build HMMs with hmmbuild.

Following is a sample PBS script that generate 28 big chunks each with 10000 groups in serial mode. Note that this step need to load all the sequences in the memory, so a machine with big memory is required. Optionally if `-f` is not specified then only the group file is split, and this does not use a lot of memory.
```bash

#!/bin/bash
#PBS -l walltime=10:00:00
#PBS -l nodes=1:ppn=1
#PBS -j oe
#PBS -N swiss_split
#PBS -o split_1000.out

fastaFile=uniprot_sorted.fasta
groupFile=sprot_cluster.group_sg
#(-s 10000 is default)
split_group -f $fastaFile -g $groupFile -p test/split_ 
```

### Step 7 ###
Use the output form Step 6, generate one HMM for each cluster. The HMMs will be saved in the same folder if they are in the same split group file. (Note: different computer clusters have different architectures and optimized compilers for running MPI programs, sometimes it's better to recompile `unifam_build` ). 
Sample script running on one medium node of viper with multi-threading:

```bash

#!/bin/bash

#PBS -N unifam_build
#PBS -q medium
#PBS -l walltime=20:00:00
#PBS -l nodes=1:ppn=48
#PBS -j oe
#PBS -o unifam_build.out

rm -f hostfile
touch hostfile
cat $PBS_NODEFILE | sort | uniq >> hostfile

source /shared/openmpi-1.6.5/gcc/bin/mpivars.sh

export OMP_NUM_THREADS=48
groupDir=test/
mpirun -machinefile hostfile -np 1 unifam_build -fd $groupDir -gd $groupDir -td /scratch/cjg -od HMM1
```

Following is an example script of running this on [Titan](https://www.olcf.ornl.gov/support/system-user-guides/titan-user-guide/). In this case, it's better to split the group and fasta files into smaller chunks to take advantage of the large number of available nodes.

```bash
#!/bin/bash

#PBS -A projName
#PBS -N pipeline
#PBS -m abe
#PBS -o pipeline.out
#PBS -e pipeline.err
#PBS -l walltime=2:00:00,nodes=30

setenv OMP_NUM_THREADS 16
groupDir=test/
aprun -n30 -d16 unifam_build -fd $groupDir -gd $groupDir -td /scratch/cjg -od HMM1
```

### Step 8 ###
Concatenate all the .hmm files together to "generate HMM database" and index it.

```bash
hmmfetch --index all.hmm
```
