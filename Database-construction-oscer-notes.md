The page collects notes from constructing the unifam database on oscer at OU.

## Environment setup

```bash
# module load ..
module load Python/3.6.4-intel-2018a

module load Biopython # this is required for step 5 
# Since UniProt release 2019_11 changes the format of FT and CC lines, this affects 
# biopython parsing process and they fixed it in the latest release of biopython. 
# It's better to install biopython yourself (pip install biopython --user) and make sure
# you are using the latest release. For more information, please see the following 2 links:
# https://github.com/biopython/biopython/issues/2417
# https://github.com/biopython/biopython/pull/2484

# the directory containing all the tools (executables) and their versions
/work/omicsbio/lizhang12/tools/UniFam/database_src/Debug/ : unifam_build; split_group
/work/omicsbio/lizhang12/tools/UniFam/database_src/scripts : annotation.py; parse_uc.py and pull_uniprot.py
# the directory containing the data, including input, intermediate, and output data
/work/omicsbio/lizhang12/database_build
```

## Construct the Database

### Step1 ###
Download all the protein sequences from UniProt, and their annotation files in flat format. Click [here](http://www.uniprot.org/downloads) for link to the download page.

For example, if you just use Reviewed (Swiss-Prot) database, 1) the sequences file is:
ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz; 2) the annotation file is:
ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.dat.gz

```bash
#uncompress the download files
gunzip uniprot_sprot.fasta.gz
gunzip uniprot_sprot.dat.gz
```

Parse the flat file `uniprot_sprot.dat` and save the protein annotation as a `dict` in a json file.

```bash
time PYTHONPATH={unifam_git_root}/src python {unifam_git_root}/src/unifam/runners/parse_swissprot_annot.py \
        --dat_file=uniprot_sprot.dat --out_file=uniprot_sprot.json
```

Split the fasta sequences in `uniprot_sprot.fasta` into 2 fasta files `uniprot_eukaryote.fasta` and `uniprot_non_eukaryote.fasta` in the given directory

```bash
time PYTHONPATH={unifam_git_root}/src python {unifam_git_root}/src/unifam/runners/split_sport_fasta.py \
        --sp_json_file=uniprot_sprot.json --sp_fasta_file=uniprot_sprot.fasta --out_dir='.'
```

### Step2 ###
Sort all protein sequences by their sequence lengths in decreasing order, and cluster them with the following criteria: pairwise identity >= **80%**, and shorter protein is at least **80%** as long as the longer protein.

We set the minimum sequence length to 30, which means proteins shorter than **30** amino acids won't be considered or clustered. We also filter out sequences longer than **5000** so that HMMER commands do not use too much memory (roughly within 1G). The clustering is done with `usearch` and the result is saved in the UC (USEARCH cluster) format. The description of the file can be found here:  [http://www.drive5.com/usearch/manual/opt_uc.html](http://www.drive5.com/usearch/manual/opt_uc.html)

_Please include the run time of each step, if it's run with job scheduling system, what's the job script?_

```bash
# you need the 64 bit version of usearch to do large jobs that require a lot of memory
# run-time < 5 min
# replace uniprot_sprot.fasta by eukaryote or non_eukaryote fasta as needed

usearch64 -sortbylength uniprot_sprot.fasta -output uniprot_sorted.fasta -minseqlength 30
usearch64 -cluster_smallmem uniprot_sorted.fasta -id .80 -uc uniprot_nomsa.uc -minsl 0.8
```

### Step3 ###
Use the usearch cluster result, and parsed protein annotation, generate the annotation for each cluster. Only annotation that is useful in Pathologic is kept.

```bash
time PYTHONPATH={unifam_git_root}/src python {unifam_git_root}/src/unifam/runners/annot_cluster.py \
        --sp_json_file=uniprot_sprot.json --uc_file=uniprot_nomsa.uc --out_file=cluster_annot.json \
        --share_thresh=0.5
```

### Step 6 ###
Split the fasta file with all Uniprot protein sequences into smaller chunks according to the group membership of the proteins. These files will be used as input for MSA with mafft, and to build HMMs with hmmbuild.

Following is a sample SBATCH script that generate 28 big chunks each with 10000 groups in serial mode. Note that this step need to load all the sequences in the memory, so a machine with big memory is required. Optionally if `-f` is not specified then only the group file is split, and this does not use a lot of memory.

```bash
#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --mem=5G
#SBATCH --time=00:10:00
#SBATCH --job-name=step6
#SBATCH --workdir=/work/omicsbio/lizhang12/database_build
#SBATCH --output=step6_%J_stdout.txt
#SBATCH --error=step6_%J_stderr.txt

fastaFile=uniprot_sorted.fasta
groupFile=sprot_cluster.group_sg
#(-s 10000 is default)
# run-time < 1 min

split_group -f $fastaFile -g $groupFile -p test/split_
```

### Step 7 ###
Use the output from Step 6, generate one HMM for each cluster. The HMMs will be saved in the same folder if they are in the same split group file. (Note: different computer clusters have different architectures and optimized compilers for running MPI programs, sometimes it's better to recompile `unifam_build` ). 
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

Following is an example script of running this on OSCER at OU. In this case, we are using 4 nodes and 20 cores for each node to split the group and fasta files into smaller chunks, **run time is 15 hours**.

```bash
#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=4
#SBATCH --ntasks=4
#SBATCH --ntasks-per-node=1
#SBATCH --job-name=step7
#SBATCH --mem=5G
#SBATCH --workdir=/work/omicsbio/lizhang12/database_build
#SBATCH --output=step7_%J_stdout.txt
#SBATCH --error=step7_%J_stderr.txt

#Step7 small mem is OK; 2 or more nodes:

#export OMPI_MCA_btl_openib_allow_ib=1
#export OMPI_MCA_btl_openib_if_include="mlx4_0:1"
export OMP_NUM_THREADS=20

groupDir=test/
mpirun unifam_build -fd $groupDir -gd $groupDir -align /home/lizhang12/bin/mafft -build /home/lizhang12/bin/hmmbuild  -td /scratch/lizhang12/unifam -od HMM
```

### Step 8 ###
Concatenate all the .hmm files together to "generate HMM database" and index it.

```bash
hmmfetch --index all.hmm
```
