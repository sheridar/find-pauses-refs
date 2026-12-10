# find-pauses container v1.3.0
#
# This adds the three programs that are required to create the gene lists, and
# are not included in v1.2.0 of the find-pauses container, on top of v1.2.0.
# Nothing in the find-pauses environment is modified, so this container is
# used to run both the find-pauses pipeline and the gene lists workflow.
#
#   docker build -t rmsheridan/find-pauses:v1.3.0 docker

FROM rmsheridan/find-pauses:v1.2.0

SHELL ["/bin/bash", "-l", "-c"]

# gtfToGenePred and genePredToBed
# * these are installed in a separate environment that is added to the end of
#   PATH, so the packages in the find-pauses environment are not changed
RUN source /opt/conda/bashrc && \
    micromamba create -y -n gene-lists -c bioconda -c conda-forge \
        ucsc-gtftogenepred=447 \
        ucsc-genepredtobed=447 && \
    micromamba clean --all --yes

ENV PATH="$PATH:/opt/conda/envs/gene-lists/bin"

# gtfparse
# * --no-deps is used so the versions of numpy and pandas in the find-pauses
#   environment are not changed, these are the only packages gtfparse
#   requires
RUN /opt/conda/envs/find-pauses/bin/python3 -m pip install \
        --no-cache-dir \
        --no-deps \
        gtfparse==1.2.1
