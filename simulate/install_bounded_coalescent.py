#!/usr/bin/env python3
"""Install the pinned authors' R sampler with PHYFUM's numerical stability fix."""

import argparse
from pathlib import Path
import subprocess
import tarfile
import tempfile

from bounded_coalescent import ASSETS, DEFAULT_R_LIBRARY, NUMERICAL_PATCH, REVISION


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, default=DEFAULT_R_LIBRARY)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--source", type=Path, help="Optional local Git clone; export only the pinned revision")
    args = parser.parse_args()
    library = args.library.resolve()
    library.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="phyfum-bounded-install-") as temporary:
        work = Path(temporary)
        archive = work / "source.tar.gz"
        if args.source:
            subprocess.run(["git", "-C", str(args.source), "archive", "--format=tar.gz",
                            "--output=" + str(archive), REVISION], check=True)
        else:
            url = f"https://codeload.github.com/DrJCarson/BoundedCoalescent/tar.gz/{REVISION}"
            subprocess.run(["curl", "--fail", "--location", "--retry", "2", url, "--output", str(archive)], check=True)
        source = work / "source"
        source.mkdir()
        with tarfile.open(archive) as tar:
            tar.extractall(source, filter="data")
        if not (source / "DESCRIPTION").exists():
            source = next(source.iterdir())
        subprocess.run(["patch", "-p1", "-i", str(ASSETS / "upstream-numerics.patch")], cwd=source, check=True)
        with (source / "DESCRIPTION").open("a") as description:
            description.write(f"PhyfumRevision: {REVISION}\nPhyfumPatch: {NUMERICAL_PATCH}\n")
        # Use the selected R runtime's dependencies, installing missing ones locally.
        expression = '''lib <- commandArgs(TRUE)[1]; .libPaths(c(lib,.libPaths()));
pkgs <- c("ape","Rcpp","jsonlite"); missing <- pkgs[!vapply(pkgs,requireNamespace,TRUE,quietly=TRUE)];
if(length(missing)) install.packages(missing,lib=lib,repos="https://cloud.r-project.org");
if(!all(vapply(pkgs,requireNamespace,TRUE,quietly=TRUE))) stop("Missing R dependencies");
install.packages(commandArgs(TRUE)[2],lib=lib,repos=NULL,type="source")'''
        subprocess.run([args.rscript, "--vanilla", "-e", expression, str(library), str(source)], check=True)
        verify = '''.libPaths(c(commandArgs(TRUE)[1],.libPaths()));
d <- packageDescription("BoundedCoalescent"); stopifnot(d$PhyfumRevision == commandArgs(TRUE)[2],
d$PhyfumPatch == commandArgs(TRUE)[3]); cat("Validated backend installed in",commandArgs(TRUE)[1],"\\n")'''
        subprocess.run([args.rscript, "--vanilla", "-e", verify, str(library), REVISION, NUMERICAL_PATCH], check=True)


if __name__ == "__main__":
    main()
