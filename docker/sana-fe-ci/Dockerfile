# Dockerfile for creating a SANA-FE CI docker image.
#  Mount the source tree at run time (see compose.yml) and use this to run
#  checks
#
# Run the following from the repository root:
#   docker compose -f docker/sana-fe-ci/compose.yml run --build --rm ci
FROM ubuntu:24.04

RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y \
    ca-certificates git make cmake gcc g++ clang libomp-dev \
    clang-format clang-tidy cppcheck valgrind libc6-dbg gcovr ruby time \
    python3 python3-dev python3-pip python3-venv pybind11-dev flex bison && \
    rm -rf /var/lib/apt/lists/*

# check_build.rb passes CLANG_PATH to CMake
ENV CLANG_PATH=/usr/bin/clang++

COPY entrypoint.sh /usr/local/bin/sanafe-ci

WORKDIR /work
CMD ["bash", "/usr/local/bin/sanafe-ci"]
