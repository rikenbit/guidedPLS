# Base Image
FROM bioconductor/bioconductor_docker:devel

# Install guidedPLS from the checked-out source (not from GitHub), with its
# tests, and run the examples and tests. A failing test fails the build.
COPY . /tmp/guidedPLS
RUN R -e "pak::local_install_deps('/tmp/guidedPLS', lib = .libPaths()[1]); \
    pak::pkg_install(c('testthat', 'knitr', 'rmarkdown'), lib = .libPaths()[1])" \
    && R CMD INSTALL --install-tests /tmp/guidedPLS \
    && mkdir -p /tmp/guidedPLS-tests \
    && R -e "if (tools::testInstalledPackage('guidedPLS', \
        types = c('examples', 'tests'), outDir = '/tmp/guidedPLS-tests') != 0L) \
        quit(status = 1)" \
    && rm -rf /tmp/guidedPLS /tmp/guidedPLS-tests
