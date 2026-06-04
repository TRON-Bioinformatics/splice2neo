# Container support

We provide a [Docker](https://www.docker.com/) image that contains all software
pre-installed for running the splice2neo analysis. However,
[apptainer](https://apptainer.org/) is our preferred method for running
splice2neo as it allows unprivileged users to run the application in a
container.

## Building the image

We use podman to build and manage our Docker images. Podman is API compatible
with Docker and provides unprivileged execution of images.

See our build script for how to build the image locally. Or just run it via

```
./build_docker.sh
```

## Apptainer

For simplicity, we currently only use a Docker build process and expect users to
use apptainer to convert the build Docker image to an apptainer image.

To run the analysis, bind your input directory into the container. The container
ships the HG19 version of BSgenome.

### Script usage

```
apptainer exec -e -B `pwd` -B /path/to/your/inputs splice2neo.sif Rscript splice2neo.R
```

### Interactive usage

```
apptainer shell -B `pwd` -B /path/to/your/inputs splice2neo.sif
```

Within the container you can now open a R-Session and execute the commands.
