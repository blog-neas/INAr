.onAttach <- function(libname, pkgname) {
    versione <- utils::packageVersion(pkgname, lib.loc = libname)

    packageStartupMessage(
        sprintf("%s package version %s", pkgname, versione)
    )
}
