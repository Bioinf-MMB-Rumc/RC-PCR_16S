FROM bitnami/bitnami-shell:10

# Install miniconda to /miniconda
RUN curl -kLO http://repo.continuum.io/miniconda/Miniconda3-latest-Linux-x86_64.sh && \
    bash Miniconda3-latest-Linux-x86_64.sh -p /miniconda -b && \
    rm Miniconda3-latest-Linux-x86_64.sh

# set the environment
ENV PATH="/miniconda/bin:$PATH" LC_ALL=C

# Install miniconda environment
RUN conda update --all && \
    conda install -c conda-forge mamba=1.1.0 && \
    mamba create -n RC-PCR python=3.10.0 pysam=0.15.3 nextflow=22.10.4 \
    simplejson=3.17.6 pandas=1.5.2 matplotlib=3.5.3 graphviz=2.50.0 -c bioconda

## activate by bash mycoprofiler env
RUN echo "source activate RC-PCR" > ~/.bashrc
ENV PATH=/miniconda/envs/RC-PCR/bin:${PATH}

# set shell
SHELL ["/bin/bash", "-c"]

RUN apt-get update && \
    apt-get install -y nano && \
    apt-get install -y fontconfig
    