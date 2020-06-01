Once the unifam database is constructed, i.e. the following are available for each protein cluster from uniprot
sequences:

* annotation
* corresponding hmm

We can now annotate a single genome or metagenome. The steps are outlined below, we will provide a script that includes all these steps and run them automatically.

## Find genetic elements

1. Use `prodigal` to call the proteins in the contigs
1. Use `RNAmmer` to get RNAs
1. Use `tRNAscan` to get tRNAs

```bash
# sample commands

```

## Match proteins to HMM profiles

The proteins found by `prodigal` are searched against the HMM database using `hmmsearch`.

```bash
# sample commands

```

## Write input files for Pathway-tools(Pathologic)

With the output from the previous steps, we can get ready for running pathway-tools.

```python
# Change the path accordingly before running these

import sys
unifam_root_dir = '~/git/unifam'
sys.path.append(f'{unifam_root_dir}/src')
from unifam.annotate.cmd_line import CmdLineGenerator
from unifam.annotate.parse_util import ProteinAnnotator
from unifam.annotate.parse_util import ProdigalOutputParser
from unifam.base.util import SysUtil
from unifam.db.usearch_helper import UsearchCluster
from unifam.db.swiss_prot_parser import SwissProtParser
from unifam.annotate.parse_util import RnaOutputReader
from unifam.annotate.pathologic_input import PathoLogicInput

# load cluster annotation
cluster_annot_path = os.path.join(unifam_root_dir, 'cluster_annot.json')
annot_dict = SwissProtParser.load_annot(cluster_annot_path)

# hmmsearch result
domtab_file = f'{unifam_root_dir}/example/oscer/MAG/hmmsearch/bin24_predict_proteins.dmotb'
domtab_df = ProteinAnnotator.parse_domtbl_file(domtab_file)

# contig information from prodigal .gbk output
gbk_file = os.path.join(unifam_root_dir, 'example/oscer/MAG/output/metagenome.prod.gbk')
contig_to_info = ProdigalOutputParser.get_contig_info(gbk_file)

# tRNA and rRNA results
mag_out_dir = os.path.join(unifam_root_dir, 'example/oscer/MAG/output')
rrna_df = RnaOutputReader.read_RNAmmer_gff(os.path.join(mag_out_dir, 'metagenome.gff'))
trna_df = RnaOutputReader.read_tRNAscan_output(os.path.join(mag_out_dir, 'metagenome.tRNA.o'))

# write all input files for pathologic
genetic_element_file = os.path.join(mag_out_dir, 'metagenome/genetic-elements.dat')
PathoLogicInput.write_genetic_element(genetic_element_file, contig_to_info, domtab_df, annot_dict, rrna_df, trna_df)

# We use placeholder for the dbID and name in the example below
PathoLogicInput.write_organism_params('organism-params.dat',
                                      PathoLogicInput.get_organism_params_dict('mag', 'U001', domain='bac'))
```

## Run pathway-tools

### Note on pathway-tools installation and copying

Upon installation, pathway-tools creates a directory keeping track of all the pathway dbs created locally
`ptools-local` at the same level as `pathway-tools` folder. Therefore `ptools-local` in one user's installation might not be writable by another user. If another user tries to run the tool, it'll report error.

A simple workaround is below.

```bash
# Copy `pathway_tool/aic_export` to a new directory.
mkdir pathway_tool
rsync -ravz orig_pathway_tool_dir/aic_export pathway_tool
cd pathway_tool
# Create symbolic link
ln -s aic-export/pathway-tools/ptools/23.5/pathway-tools pathway-tools

# edit pathway-tools to change the paths properly

# init config pathway-tools
./pathway-tools -config
```


```bash
jcross@schooner1:jcross $ /work/omicsbio/jcross/tools/pathway_tool/pathway-tools \
        -no-cel-overview -no-web-tip -no-patch-download -no-web-cel-overview \
        -disable-metadata-saving -no-pre-calc-iphone-data -patho MAG/output/metagenome
```
