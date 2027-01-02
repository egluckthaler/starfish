<!--- TOC START -->
## Table of Contents

   1. [Main workflow and dependencies](#main-workflow-and-dependencies)
   2. [Additional dependencies](#additional-dependencies)
   
<!--- TOC END -->

## Main workflow and dependencies

### Option 1: install via anaconda (recommended; works on linux machines)

set conda config channels to the right priorities:

```
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict
```

create a new conda environment with starfish:

```
conda create -c egluckthaler -n starfish python=3.8 starfish
```

this installs the latest stable version. To install the latest beta version instead (currently v2.1.0, which this documentation describes):

```
conda create -c egluckthaler/label/beta -n starfish python=3.8 starfish
```

make sure this environment is activated anytime you want to use starfish:

```
conda activate starfish
```

update regularly to ensure you are using the latest version:
```
conda update -c egluckthaler starfish
```

### Option 2: install via mamba (works on linux machines)

```
mamba create -c egluckthaler -n starfish python=3.8 starfish
```

or, for the latest beta version:

```
mamba create -c egluckthaler/label/beta -n starfish python=3.8 starfish
```

### Option 3: pull apptainer i.e., singularity image (works on all machines)

using apptainer:

```
apptainer pull starfish.sif oras://ghcr.io/egluckthaler/starfish:latest
```

or using singularity:

```
singularity pull oras://ghcr.io/egluckthaler/starfish:latest
```

to pull a specific version, including a beta version, replace `latest` with its number, e.g. `starfish:2.1.0`

### Option 4: clone repo via git (works on linux machines)

start by cloning the latest version of this github repository:

```
git clone https://github.com/egluckthaler/starfish.git
cd starfish/
```

then use conda to install other dependencies into a new, dedicated environment:

```
conda env create --file starfish.yml
```

activate the new conda environment anytime you want to use starfish:

```
conda activate starfish
```

CNEFinder, a customized version of ```cnef``` by [Ayad et al. 2017](https://pubmed.ncbi.nlm.nih.gov/30423090/), is optional: only `starfish flank`, which was retired in v1.2.0, uses it. To install it anyway:

```
cd CNEFinder/
./pre-install.sh
```

compile CNEFinder as follows (only works for linux machines):

```
make -f Makefile
```

finally, add the following lines to your .bash_profile or .bashrc (replace the placeholder paths with the absolute paths to the requested directories on your machine):

```
export PATH=$PATH:/path/to/starfish/directory/bin/
export PATH=$PATH:/path/to/CNEFinder/directory/ # only if you installed CNEFinder
```

starfish comes with a command auto-completion, which can be activated by adding these additional lines to your .bash_profile or .bashrc (note: will only work if starfish is accessible on the commandline as soon as you log in and requires that the package bash-completion is installed):

```

if [ -f $(dirname "$(which starfish)")/../aux/bash-completion.sh ]; then
    source $(dirname "$(which starfish)")/../aux/bash-completion.sh
fi
```

## Additional dependencies

`R` and the R packages `gggenomes` and `svglite` are used by `starfish locus-viz`. They are installed with starfish from v2.1.0 onwards, and by `starfish.yml`. For earlier versions, install them in an environment of their own and add that environment to the end of your PATH:

```
conda create -n gggenomes -c conda-forge r-gggenomes=1.2.0 r-svglite
export PATH=$PATH:$(conda info --base)/envs/gggenomes/bin
```

`foldseek` is only used by `starfish structurefilter`. It can't be installed in the same conda environment as starfish because its dependencies conflict with those of other tools starfish uses, so install it in an environment of its own and add that environment to the end of your PATH:

```
conda create -n foldseek -c conda-forge -c bioconda foldseek=10.941cd33
export PATH=$PATH:$(conda info --base)/envs/foldseek/bin
```

add the `export` line to your .bash_profile or .bashrc to make `foldseek` available every time you log in.
