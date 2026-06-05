FROM ghcr.io/prefix-dev/pixi:0.70.0 AS build

WORKDIR /package

COPY ./pixi.* ./

RUN pixi install

COPY ./renv ./renv
COPY ./renv.lock ./renv.lock
COPY ./.Rprofile ./.Rprofile

# Ensure tar options can complete with restricted capabilities.
ENV TAR_OPTIONS="--no-same-owner --no-same-permissions"

# Ensure the library is not part of the local renv dir. This would happen as
# renv can't see the local project structure because we haven't copied it yet.
# We also want to keep this for the final image as the package will be
# installed there.
ENV RENV_PATHS_LIBRARY_ROOT=/renv/library

# Ensure packages are copied, not symlinked when working with the cache.
ENV RENV_CONFIG_CACHE_SYMLINKS=FALSE

# Install splice2neo using the dev environment for exact dependencies. Share the
# source cache between builds for faster installs as packages shouldn't need to
# be downloaded.
RUN --mount=type=cache,target=/root/.cache/R/renv/source \
    pixi run install-deps

# These are roughly ordered by expected rate of change.
COPY ./LICENSE* ./
COPY ./data ./data
COPY ./inst ./inst
COPY ./vignettes ./vignettes
COPY ./man ./man
COPY ./R ./R
COPY ./tests ./tests
COPY ./.Rbuildignore ./.Rbuildignore
COPY ./_pkgdown.yml ./_pkgdown.yml

COPY ./DESCRIPTION ./DESCRIPTION
COPY ./NAMESPACE ./NAMESPACE

# Final install of the package.
RUN --mount=type=cache,target=/root/.cache/R/renv/source \
    pixi run install

# Create shell-hook bash scripts to activate the default & dev environments.
RUN pixi shell-hook --environment default > /pixi-shell-hook-default.sh
RUN pixi shell-hook --environment dev > /pixi-shell-hook-dev.sh

# Persist path to R library in the shell hook.
RUN pixi run R -q -e \
    'lib_path <- stringr::str_glue("export R_LIBS_USER=\"{.libPaths()[1]}\""); \
     writeLines(lib_path, file("/pixi-shell-hook-default.sh", open = "a")); \
     writeLines(lib_path, file("/pixi-shell-hook-dev.sh", open = "a"))'

# Extend the shell-hook scripts to run the command passed to the container.
RUN echo 'exec "$@"' \
    | tee --append /pixi-shell-hook-default.sh \
    >> /pixi-shell-hook-dev.sh

# Test as similar to prod as possible.
FROM docker.io/ubuntu:24.04 AS test

# For tests, the whole package needs to be copied.
# Note that the "prefix" (path) needs to stay the same as in the build container
COPY --from=build /package /package
COPY --from=build /pixi-shell-hook-dev.sh /pixi-shell-hook-dev.sh
COPY --from=build /renv/library /renv/library

# For debugging tests this is convenient.
# See the prod section for an explanation.
ENTRYPOINT ["/bin/bash", "/pixi-shell-hook-dev.sh"]

# Run tests as similar to a normal command as possible.
CMD ["R", \
     "-q", \
     "-e", \
     "testthat::test_local('/package', load_package = 'installed')"]

# Probably best if that is the same as the base image for pixi.
FROM docker.io/ubuntu:24.04 AS production

# Same as test, but we only copy the pixi env from the package.
COPY --from=build /package/.pixi/envs/default /package/.pixi/envs/default
COPY --from=build /pixi-shell-hook-default.sh /pixi-shell-hook-default.sh
COPY --from=build /renv/library /renv/library

# Set the entrypoint to the shell-hook script (activate the environment and run
# the command). No more pixi needed in the prod container.
ENTRYPOINT ["/bin/bash", "/pixi-shell-hook-default.sh"]

# Ensure that by default the container opens a shell.
CMD ["bash"]
