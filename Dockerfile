FROM idaholab/moose:latest

# this docker image is based on the rocky linux
# we are using it to make the build system a bit faster
# right now sleddog is private and only Me, Micah and Yue can
# access it. I will update that in the future

ENV SLEDDOG_KENNEL="https://github.com/magnoxemo/sleddog.git"


RUN git clone --recursive ${SLEDDOG_KENNEL} dog_house/sleddog

WORKDIR dog_house/sleddog/build

RUN cd dog_house/sleddog/build && \
    export PATH="/opt/libmesh/install/bin:$PATH" && \
    EIGEN3_ROOT="/opt/libmesh/include" cmake .. && \
    make -j ${nproc}