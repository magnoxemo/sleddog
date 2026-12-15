FROM idaholab/moose:latest

# this docker image is based on the rocky linux
# we are using it to make the build system a bit faster
# right now sleddog is private and only Me, Micah and Yue can
# access it. I will update that in the future

ARG SLEDDOG_KENNEL="https://github.com/magnoxemo/sleddog.git"
# branch, tag or commit sha to build (CI passes the commit under test)
ARG SLEDDOG_REF=main

RUN git clone ${SLEDDOG_KENNEL} dog_house/sleddog && \
    cd dog_house/sleddog && \
    git fetch origin ${SLEDDOG_REF} && git checkout FETCH_HEAD && \
    git submodule update --init --recursive

WORKDIR dog_house/sleddog/build

RUN source /environment && export PATH="/opt/libmesh/bin:$PATH" && \
    EIGEN3_ROOT="/opt/libmesh/include" cmake .. && \
    make -j $(nproc)