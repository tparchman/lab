# Workflow for cleaning contaminants via tapioca pipeline, parsing barcodes, and splitting fastqs

This markdown will walk through the entire process of going from raw sequence data (a single FASTQ file from one sequencing lane) to individual sample FASTQs. All necessary scripts and software is contained within the companion tarball `tapioca_parse_split.tar.gz`.

## Preparing directories and environments

1.  Download the tarball into your location of choice

    ```sh
    curl -L -o <TARGET_DIRECTORY>/tapioca_parse_split.tar.gz \
    https://github.com/tparchman/lab/raw/master/general_analysis_workflows/clean_parse_split/tapioca_parse_split.tar.gz
    ```
2.  Make sure you already have conda (or miniconda) set up. If you do, proceed to **STEP 3**. If not, do the following.

    Gathering miniconda install (puts in home directory, direct elsewhere if necessary):
    ```sh
    wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O ~/miniconda3/miniconda.sh
    ```

    Make your miniconda directory

    ```sh
    mkdir ~/miniconda3
    ```

    Install:
    ```sh
    bash ~/miniconda3/miniconda.sh -b -u -p ~/miniconda3
    ```

    This should set it up so that you are **NOT** in conda by default when you login to the server. This can be preferred when you're using server modules that depends on global (not conda) paths.

    To start conda, add a basic alias. On wallace or contorta, this should go in `.bash_aliases`. If this hasn't already been created
    ```sh
    nano ~/.bash_aliases
    ```

    Add the following lines and save the file (<kbd>Ctrl</kbd>+<kbd>x</kbd>)
    ```sh
    # to start up conda base env
    alias startConda='source ~/miniconda3/bin/activate`
    ```

    Now exit the server and log back on. You should be **outside** of conda. Running `startConda` should then get you into `[base]`.

3.  Unpack the tarball.
    ```sh
    tar -xzf tapioca_parse_split.tar.gz
    ```

    You should now see a folder called `tapioca` that contains all the necessary files and executables for the remainder of this markdown.

    With the directory now created, get rid of the tarball.
    ```sh
    rm tapioca_parse_split.tar.gz
    ```

4.  Create the conda environment for running tapioca and other perl scripts.

    First make sure you are in conda `[base]`. Find the `tapioca.yml` in `tapioca/envs/`. Create the environment:
    ```sh
    conda env create -f tapioca.yml
    ```

    Accept all necessary terms of service.

5.  Install `fqutils`. This package source is also in `tapioca/envs/`.

    Activate your tapioca environment
    ```sh
    conda activate tapioca
    ```

    Check that the proper environment is active. This should output something like `...../miniconda3/envs/tapioca`. 
    ```sh
    echo $CONDA_PREFIX
    ```

    Unpack fqutils tarball
    ```sh
    tar -xzf fqutils-0.4.1-dev.tar.gz
    ```

    Go into the `fqutils` folder
    ```sh
    cd fqutils
    ```

    Install with `make`
    ```sh
    autoreconf -fi
    ./configure --prefix=$CONDA_PREFIX
    make
    make install
    cd ..
    rm -rf fqutils
    ```

    Check that you've got the `fqu_cull` command. Should output something like `...../envs/tapioca/bin/fqu_cull`
    ```sh
    which fqu_cull
    ```
    
6.  Install additional perl modules through `cpanm`. There are 14 in total and can be installed all at once.

    **A couple of these modules are finicky to install. The modifications below worked on wallace and contorta as of Nov. 2026. If installation fails on any of these modules, contact Seth.**
    ```sh
    mkdir -p /tmp/xlocale_shim
    echo '#include <locale.h>' > /tmp/xlocale_shim/xlocale.h
    export CPATH=/tmp/xlocale_shim
    cpanm --notest Bio::SeqReader@0.1.3 Capture::Tiny@0.50 Class::Inspector@1.36 Devel::CheckLib@1.16 File::ShareDir@1.118 File::ShareDir::Install@0.14 Mock::Config@0.05 Text::LevenshteinXS@0.03 XML::NamespaceSupport@1.12 XML::Parser@2.58 XML::SAX@1.02 XML::SAX::Base@1.09 XML::SAX::Expat@0.51 XML::Simple@2.25
    unset CPATH
    ```

    Double check that all modules installed successfully. If all 14 show `ok`, you're good to go.
    ```sh
    for m in Bio::SeqReader Capture::Tiny Class::Inspector Devel::CheckLib File::ShareDir File::ShareDir::Install Mock::Config Text::LevenshteinXS XML::NamespaceSupport XML::Parser XML::SAX XML::SAX::Base XML::SAX::Expat XML::Simple; do
        perl -M$m -e "print qq{ok  $m\n}" 2>&1 | head -1
    done
    ```

    If full installation was completed successfully, clean up the shim directory
    ```sh
    rm -rf /tmp/xlocale_shim
    ```

    At this point the environment and all necessary dependencies are set up.

    ### **All remaining commands and scripts should be run with the `tapioca` environment activated.**

## Cleaning contaminants with tapioca pipeline

More information about this pipeline can be found in `tapioca/README.md`. You can also view the git repo [here](https://github.com/ncgr/tapioca).

The default use of the pipeline presented here is intended to remove 3 types of "contaminants":
    
+ **Illumina oligos** - specifically *adapter dimers* where two adapters ligate to each other as opposed to a target DNA sequence. *I think* oligos that appear as a read-through on short inserts is detected in the barcode parsing (next step) and stripped there.
+ **PhiX** - a viral genome spiked into Illumina sequencing reads primarily to calibrate optical sensors and provide a baseline for a run's error rate and quality scores.
+ **E. coli** - present in pretty much any NGS sequencing workflow. Enzymes and reagents are often manufactured inside engineered E. coli cells, so trace amounts are expected to pass through and amplify in library prep.

There may be specific (albeit rare) scenarios where it makes sense to check for other contaminants. The script below can easily add in additional contaminat references in the form of a `bowtie index`. *Details on how to create those could be added to this README later...*

The cleaning step is a single script called `clean_contaminants.sh` found within `tapioca/scripts/`

At the top of the script is the usage details which state:

```
Usage: clean_contaminants.sh -i <INPUT_FASTQ> -o <OUTPUT_PREFIX> [-t <TAPIOCA_DIR>]
                              [-x <NAME:DB:PCT>]

   -i  Input FASTQ (plain or .gz)
   -o  Prefix for all output files (e.g. ELAT_1)
   -t  Path to the tapioca folder (optional). Default: the folder one level above
       this script (i.e. this script lives in tapioca/scripts/). The tapioca folder
       must contain src/tap_contam_analysis and a contaminants/ folder of indexes.
   -x  Extra contaminant (optional, repeatable), e.g. -x yeast:sc_s288c:80

Example:
   nohup bash ~/tapioca/scripts/clean_contaminants.sh \
       -i 2_KREL25_S1_L001_R1_001.fastq -o ELAT_1 \
       > ELAT_1.cleaning.log 2>&1 &
```

Technically you should be able to feed the script a compressed fastq file. However, bowtie still has to do its own decompression, so it doesn't save any time (also I never tested this). I would recommend decompressing your fastq prior to running the script.

Note that if you've installed the full tapioca folder as directed at the start of this README, the contaminant files and tapioca executables are already prepared and located in the correct relative paths. Therefore, `-t` is an optional argument that can be used if the tapioca folder has been moved or exists independently of this script. By default, the script cleans the 3 main contaminants listed above with additional ones being added via `-x`. Default match thresholds are based on tapioca recommendations. As you can see in the script, those are:

```sh
# --- Contaminants to search for, written as name:database:pct ---
# "database" is a bowtie2 index inside <tapioca folder>/contaminants (or a full path).
# "pct" is the minimum % of a read that must align for it to be flagged.
CONTAMINANTS=(
    "ill:illumina_oligos:20"
    "phix:phix174:80"
    "ecoli:ecoli-k-12:80"
)
```

The initial step of the script is to flag reads in your fastq that match reads in the contaminant lists. Each contaminant source is scanned in parallel. The underlying bowtie commands that tapioca calls uses 2 threads. Therefore, ***a single run of this script on the 3 default contaminants uses 6 threads***. I have not made this adjustable in part because changing the bowtie defaults underneath the tapioca wrappers is a bit complicated. I'm also unsure which aspects of the bowtie commands are run in parallel and if increased job splitting actually improves the processing bottleneck.

This script should always be run with `nohup` as the script example shows. When the following is run:

```sh
nohup bash ~/tapioca/scripts/clean_contaminants.sh \
    -i Romero_260612_S1_L001_R1_001_B.fastq \
    -o elel26_extra \
    > elel26_extra.cleaning.log 2>&1 &
```

6 output files are produced:

+ **3 contaminant hit files** - these are a summary of the contaminant reads found within the fastq along with a count for the number of times that read appeared. They would be named:

    + `elel26_extra_readstofilter_ecoli.txt`
    + `elel26_extra_readstofilter_ill.txt`
    + `elel26_extra_readstofilter_phix.txt`
    
    Additional hit files would exist if other contaminant databases were added with `-x`
+ **process/error log** - should be empty, but would have information if something went wrong or some command failed. Typically this would occur from an incompletely installed or inactive environment. This is the only file that might be named with a different prefix as at is defined through stdout redirection, not internally by the script.

    + `elel26_extra.cleaning.log`
+ **cleaned fastq** - same format as your input fastq but only reads that pass contaminant filtering

    + `elel26_extra_clean_reads.fastq`
+ **summary report** - lists total reads, reads that pass filtering, and the number of reads removed based on the contaminant class

    + `elel26_extra_contamsummary.txt`

A quick look at the process log and summary report should confirm if cleaning was successful. If so, you can delete the contaminant hit files and process log. **IF YOUR RAW FASTQ IS BACKED UP ELSEWHERE**, you can also delete that. The summary report is worth keeping for records and the cleaned fastq is used in the next step (barcode parsing).

## Parsing barcodes

In this section, the goal is to identify barcode sequences at the start of each read in the clean fastq file and match those barcodes to the appropriate sample ID. That sample ID is then written into the read's header. Then, reads can be split into separate fastq files (next section) - one for each sample.

Because improperly formatted barcode keys screw up all downstream analysis, I have added some extra checks in this section to help ensure that split fastqs are reliable.

### Parsing Part I - checking plate map consistency

The goal here is to generate a visualization of sample plates independent of a barcode key and based purely on the fastq itself. These *"pure barcode maps"* can then be compared to sample ID maps. This will be especially helpful when not all wells in a given plate hold a sample and library prep was done with multichannel pipetting. This step should rarely show issues if sample maps are generated carefully. However, it is useful because it is a relative fast diagnostic and will be more informative to fixing plate map issues when something is off. 

1.  Run the script `plate_map_check.pl`. This is a simplified  version of the full parsing script (in Part II), where only exact barcode matches are identified. All barcodes and their associated plate/well positions are checked and reads per barcode are tallied. 

    ***NOTE: THIS IS BASED ON STANDARD PARCHMAN DDRADSEQ BARCODES (8 PLATES), OTHER BARCODING METHODS MAY REQUIRE SCRIPT MODIFICATION***

    If you are running this script from the standard `tapioca` directory (i.e. within `tapioca/scripts/`), the input barcode key (`tapioca/barcode_locations.csv`) is identified correctly by default and does not need to be passed as an argument. If you have moved the script or the barcode key, you can override with `-k <KEYFILE_LOCATION>`.

    + `-i` = input fastq (contaminant cleaned)
    + `-o` = output file prefix

    ```sh
    nohup perl ~/tapioca/scripts/plate_map_check.pl \
        -i elel26_extra_clean_reads.fastq \
        -o elel26_extra \
        > elel26_extra_platecheck.err.log 2>&1 &
    ```

    On a 1.5 billion read fastq, this takes ~1 hour to run.

    In this example, this will produce a file called `elel26_extra_platecheck.txt` that is tab-separated where each line is a barcode location (in the format `PLATE_WELL` where PLATE = 1A, 2A, 3A, etc. and WELL is a 2-character combination of plate row and column) and the number of reads for that barcode location. Reads are exact matches so these will be slightly less than the reads produced by the actual parsing script (Part II), but are sufficient for identifying wells with/without samples.

2. View the expected plate maps using the script `visualize_plates.py`. This takes the `*_platecheck.txt` file from the previous step and produces a visualization of which barcodes appear at high enough frequency to suggest a sample location. To view this in the terminal directly run:

    ```sh
    ~/tapioca/scripts/visualize_plates.py elel26_extra_platecheck.txt 30000 --plain
    ```

    ```sh
    ~/tapioca/scripts/visualize_plates.py elel26_extra_platecheck.txt 30000 > elel26_extra_platemaps.txt
    ```

    ```sh
    ~/tapioca/scripts/visualize_plates.py elel26_extra_platecheck.txt 30000 --html elel26_extra_platemaps.html
    ```

    ```sh
    less -R elel26_extra_platemaps.txt
    ```

    <p align="center" width="100%">
        <img width="90%" src="plate_map_ex.png"> 
    </p>


    Making barcode keys:

    ```r
    library(tidyr)
    library(dplyr)
    library(readr)
    library(stringr)
    library(readxl)

    getPlate <- function(file, plateOrder, barPlate, fileOffset, plateOffset){
    rowI <- (plateOrder-1)*(9+plateOffset) + fileOffset
    plateDF = read_xlsx(file, range = cell_rows(rowI:(rowI+8))) %>%
        rename(wellRow = 1) %>%
        mutate(Plate = paste0(as.character(barPlate), 'A')) %>%
        relocate(Plate)
    return(plateDF)
    }

    barcodes <- read.csv('barcode_info_2018.csv')
    ```

    ```r
    library26 <- rbind(getPlate('~/gh/ELEL/ELEL_extraction_plates_0426.xlsx',
                                plateOrder = 1, barPlate = 1, fileOffset = 1, plateOffset = 1),
                       getPlate('~/gh/ELEL/ELEL_extraction_plates_0426.xlsx',
                                plateOrder = 2, barPlate = 2, fileOffset = 1, plateOffset = 1),
                       getPlate('~/gh/ELEL/ELEL_extraction_plates_0426.xlsx',
                                plateOrder = 3, barPlate = 3, fileOffset = 1, plateOffset = 1),
                       getPlate('~/gh/ELEL/ELEL_extraction_plates_0426.xlsx',
                                plateOrder = 4, barPlate = 5, fileOffset = 1, plateOffset = 1),
                       getPlate('~/gh/ELEL/ELEL_extraction_plates_0426.xlsx',
                                plateOrder = 5, barPlate = 6, fileOffset = 1, plateOffset = 1)) %>%
    pivot_longer(cols = 3:14, names_to = 'wellCol', values_to = 'ID') %>%
    arrange(Plate, as.integer(wellCol), wellRow) %>%
    filter(is.na(ID) == F) %>%
    mutate(Well = paste0(wellRow, as.character(wellCol))) %>%
    left_join(barcodes, by = c('Plate', 'Well')) %>%
    select(BARCODE_ID, BARCODE, ID)

    write.csv(library1, 'elel24_lib1_barcodes.csv', row.names = F, quote = F)
    ```

    Updated running parsing script:

    **Should have something here about how barcode sequences MUST be in 2nd column, and sample IDs MUST be in 3rd column** 

    ```sh
    nohup ~/me/tapioca/scripts/parse_barcodes.pl \
        elel26_barcodes.csv elel26_orig_clean_reads.fastq VH00347 \
        > elel26_orig.parsing.log 2>&1 < /dev/null &
    ```

    The progress of a parsing job can be checked with

    ```sh
    tail -n 20 <PARSED_FILE> | grep ' -- ' | tail -n 1
    ```

    This can be compared to the number of clean reads in `*contamsummary.txt`

    Running fastq splitting:

    ```sh
    nohup perl split_fastq.pl barcode_key.csv cleaned.fastq > split_report.txt 2>&1 < /dev/null &
    ```