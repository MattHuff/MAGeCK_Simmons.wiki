This page covers two programs that I used to help Tim Simmons with his sgRNA analysis program.

## Count Spacers

This is a python script obtained from [here](https://github.com/fengzhanglab/Screening_Protocols_manuscript/blob/master/count_spacers.py). Keep in mind that this script uses Python2 - not Python3 - so make sure you are in an environment with easy access to Python2. We used this script in the beginning of the collaboration, but switched to MAGeCK as it had more robust output options. However, I am keeping the documentation to 

Within this script, you may want to edit the `KEY` variable on line 12, which defines the sequence directly before the gRNA to determine guide position. For example, Tim used the key "CGAAACACCG" throughout his analyses. However, this program will automatically add a guanine at the end of the sequence unless `-no-g` is chosen. Because this key ends with a guanine, I set the key to `CGAAACACC`.

Run this script as follows:

```
python2.7 count_spacers.py -f H30_Joshi_May2023_S1_L001_R1_001.fastq -o H30_count_dict.csv -i ../simmons_crispr/human_geckov2_library_a_09mar2015.fixed.csv
```

Where `-f` is your Fasta sequence file, `-o` is the output file (in addition to a `statistics.tsv` file), and `-i` is the guide RNA library file. The format of that file should look like this:

```
gene_id,UID,seq,
A1BG,HGLibA_00001,GTCGCTGAGCTCCGATTCGA,
A1BG,HGLibA_00002,ACCTGTAGTTGCCGGCGTGC,
A1BG,HGLibA_00003,CGTCAGCGTCACATTGGCCA,
A1CF,HGLibA_00004,CGCGCACTGGTCCAGCGCAC,
A1CF,HGLibA_00005,CCAAGCTATATCCTGTGCGC,
A1CF,HGLibA_00006,AAGTTGCTTGATTGCATTCT,
A2M,HGLibA_00007,CGCTTCTTAAATTCTTGGGT,
A2M,HGLibA_00008,TCACAGCGAAGGCGACACAG,
A2M,HGLibA_00009,CAAACTCCTTCATCCAAGTC,
```

When I obtained these files, they were in DOS format, where the line break character is `^M`, resulting in a noeol error in the files. I created copies of these files and corrected this error.

## MAGeCK

[Model-based Analysis of Genome-wide CRISPR-Cas9 Knockout (MAGeCK)](https://sourceforge.net/p/mageck/wiki/Home/) was used as our main program throughout most of the project. 

### Installing MAGeCK

I installed MAGeCK following [their documentation](https://sourceforge.net/p/mageck/wiki/install/) for installing via [Conda](https://docs.conda.io/projects/miniconda/en/latest/). If Conda is not available for you, install it (or [Mamba](https://mamba.readthedocs.io/en/latest/mamba-installation.html#mamba-install)) before running the next steps. If you install Mamba instead, you can interchangeably run `conda` or `mamba` as your command, but if you install Conda, only use `conda` as your command.

```
# Create new environment with MAGeCK installed
conda create -c bioconda -c conda-forge -n mageckenv mageck

# Activate environment
conda activate mageckenv
```

You will not need to recreate this environment every time, but you do need to activate the environment every time you login to the server.

### Library Correction

You cannot use the same library files as was used in the `count_spacers.py` script, because the order of files is not the same. In the earlier script, it was `gene_id,UID,seq,`. For MAGeCK, it expects the order to be `UID,seq,gene_id`:

```
UID,seq,gene_id
HGLibA_00001,GTCGCTGAGCTCCGATTCGA,A1BG
HGLibA_00002,ACCTGTAGTTGCCGGCGTGC,A1BG
HGLibA_00003,CGTCAGCGTCACATTGGCCA,A1BG
HGLibA_00004,CGCGCACTGGTCCAGCGCAC,A1CF
HGLibA_00005,CCAAGCTATATCCTGTGCGC,A1CF
HGLibA_00006,AAGTTGCTTGATTGCATTCT,A1CF
HGLibA_00007,CGCTTCTTAAATTCTTGGGT,A2M
HGLibA_00008,TCACAGCGAAGGCGACACAG,A2M
HGLibA_00009,CAAACTCCTTCATCCAAGTC,A2M
```

I created versions of the libraries matching this format using the following python script:

```
import re, sys
import pandas as pd

in_df = sys.argv[1]

df = pd.read_csv(in_df, sep=',')
df = df[['UID', 'seq', 'gene_id']]

out_df = re.sub("fixed","MAGeCK", in_df)
df.to_csv(out_df, sep=',', index=False)
```

Run this in an environment where the `pandas` package is available with `reorder_columns.py human_geckov2_library_a_09mar2015.fixed.csv`. You can follow the commands I used earlier to create an environment with MAGeCK to create one with Pandas.

## Running MAGeCK with Raw Reads

We will run MAGeCK on the raw read FASTQ files. MAGeCK will estimate sgRNA length based on the presence of key adapter sequences.

### General Options Breakdown

* `count` - The "count" command uses the fastq files to produce a count table, which is then used downstream of this command. This command automatically determines a trimming length for each input read, and searches the read for sgRNA sequences.
   * This command needs a library name for each sample (`--sample-label`). Make sure the order of your library samples match the order of your files.
   * If you are working with paired-end reads, you need to include two sets of fastq files. Your forward/R1 reads will be listed after `--fastq`, while your reverse/R2 reads will be listed after `--fastq-2`. Keep these in the same order as the library names I mentioned above.
   * If you are working with single-end reads, only include `--fastq`.
* `test` - This command uses the count tables produced by the `count` command to compare your conditions.
   * One sample is used as the control `-c`, and the other is the `-t`.

### May 2023 Data

#### Concatenate Gecko v2 libraries

```
cat human_geckov2_library_a_09mar2015.MAGeCK.csv human_geckov2_library_b_09mar2015.MAGeCK.csv > combined_human_geckov2_library_09mar2015.MAGeCK.csv
```

#### Day 6 (Paired-End)

```
mageck count -l combined_human_geckov2_library_09mar2015.MAGeCK.csv -n Human_L30H30_day6 --sample-label L30,H30 --fastq joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/L30_Day6_S1_R1_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day6_S2_R1_001.fastq.gz --fastq-2 joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/L30_Day6_S1_R2_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day6_S2_R2_001.fastq.gz

# Test 1: L30 as control
mageck test -k Human_L30H30_day6.count.txt -t H30 -c L30 -n Human_L30H30_day6_test

# Test 2: H30 as control
mageck test -k Human_L30H30_day6.count.txt -t L30 -c H30 -n Human_H30L30_day6_test
```

#### Day 7 (Paired-End)

```
mageck count -l combined_human_geckov2_library_09mar2015.MAGeCK.csv -n Human_L30H30_day7 --sample-label L30,H30 --fastq joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/L30_Day7_S3_R1_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day7_S4_R1_001.fastq.gz --fastq-2 joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/L30_Day7_S3_R2_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day7_S4_R2_001.fastq.gz

# Test 1: L30 as control
mageck test -k Human_L30H30_day7.count.txt -t H30 -c L30 -n Human_L30H30_day7_test

# Test 2: H30 as control
mageck test -k Human_L30H30_day7.count.txt -t L30 -c H30 -n Human_H30L30_day7_test
```

#### Biological Replicates

```
mageck count -l combined_human_geckov2_library_09mar2015.MAGeCK.csv -n Human_BioReps --sample-label L30_day6,L30_day7,H30_day6,H30_day7 --fastq joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/L30_Day6_S1_R1_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/L30_Day7_S3_R1_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day6_S2_R1_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day7_S4_R1_001.fastq.gz --fastq-2 joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/L30_Day6_S1_R2_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/L30_Day7_S3_R2_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day6_S2_R2_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day7_S4_R2_001.fastq.gz

# Test 1: L30 Samples as Controls
mageck test -k Human_BioReps.count.txt -t H30_day6,H30_day7 -c L30_day6,L30_day7 -n Human_BioReps_L30_test

# Test 2: H30 Samples as Controls
mageck test -k Human_BioReps.count.txt -t L30_day6,L30_day7 -c H30_day6,H30_day7 -n Human_BioReps_H30_test
```

#### H30 (Paired-End)

```
mageck count -l combined_human_geckov2_library_09mar2015.MAGeCK.csv -n Human_day6day7_H30 --sample-label day6,day7 --fastq joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day6_S2_R1_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day7_S4_R1_001.fastq.gz --fastq-2 joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day6_S2_R2_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day7_S4_R2_001.fastq.gz

# Test
mageck test -k Human_day6day7_H30.count.txt -t day7 -c day6 -n Human_day6day7_H30_test
```

#### L30 (Paired-End)

```
mageck count -l combined_human_geckov2_library_09mar2015.MAGeCK.csv -n Human_day6day7_L30 --sample-label day6,day7 --fastq joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/L30_Day6_S1_R1_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/L30_Day7_S3_R1_001.fastq.gz --fastq-2 joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/L30_Day6_S1_R2_001.fastq.gz joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/L30_Day7_S3_R2_001.fastq.gz

# Test
mageck test -k Human_day6day7_L30.count.txt -t day7 -c day6 -n Human_day6day7_L30_test
```

## Cutadapt and Bowtie2 - attempts to introduce mismatching

The initial results of MAGeCK for this data was not promising - only 40% of the total reads in the input files matched sgRNA sequences in the library files. We wanted to try and follow MAGeCK's [Advanced Tutorial](https://sourceforge.net/p/mageck/wiki/advanced_tutorial/), which includes steps to run CutAdapt and Bowtie2 to improve base mismatching. I could not get this to work - the results of Bowtie2 did not give me alignments to work with - but I will provide some commands in the hopes that someone else can.

I created an environment containing necessary packages for this steps. You can import this environment with the following command:

```
mamba env create --file bowtie2.yaml
```

### Bowtie2 Index Files

Bowtie2 requires an index file, which serves as a way to make alignment simpler for the computer. We will use the library files we have created so far to create this index, but you can only index a FASTA format file. First, we will create a FASTA version of this library file:

```
awk -F ',' '{print ">"$1"\n"$2}' human_geckov2_library_a_09mar2015.MAGeCK.csv > HumanA_library.fa
```

This command was derived from the MAGeCK advanced documentation, but it does not take into account the fact that our input file has a header line; you will need to delete the first two lines of this FASTA file so that you are left with only true sequence data. Now, generate the index files with the following command:

```
bowtie2-build HumanA_library.fa bowtie2_ind_HumanA
```

### Cutadapt

```
cutadapt -g "CGAAACACCG;min_overlap=6;max_error_rate=0.2...GTTTT;min_overlap=5" -j 20 -o H30_Day6_trimmed.fastq ../joshilab-ajcgc-aj-17582-PwhqP7oLgX0D5w1r/H30_Day6_S2_R1_001.fastq.gz
```

### Bowtie2

```
bowtie2 -x bowtie2_ind_HumanA -U H30_Day6_trimmed.fastq -N 1 --norc | samtools view -bS - > H30_Day6.bam
```