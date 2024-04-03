
# Most of the common steps of the build are specified here. The
# lower-level plumbing is done by the `ci-backend` project.

export project_name=gf2x 
: ${CI_PROJECT_URL=https://gitlab.inria.fr/gf2x/gf2x} 
export build_system=autotools 
 
# needs_bc=1 
# needs_python=1 
needs_perl=1 
# needs_optional_hwloc=1 
# needs_optional_ecm=1 
# needs_optional_fmt=1 
needs_gmp=1 

tweak_tree_before_configure() {
    # This is really specific to gf2x
    if [ "$remove_gpl_sources" ] ; then
        ln -sf "toom-gpl-placeholder.c" "$source_tree"/toom-gpl.c
        $ECHO_E "${CSI_BLUE}Removing toom-gpl.c (trying an LGPL test)${CSI_RESET}"
    fi
}

step_configure() {
    if [ "$GMP" ] ; then
        step_configure_autotools_default --with-gmp="$GMP"
    else
        step_configure_autotools_default
    fi
}

build_steps="build"
build_step_name_build="Building"
step_build() {
     (cd "$build_tree" ; "${MAKE}" -j$NCPUS)
}


check_environment() { : ; }

step_coverage_base() { fatal_error "coverage not set up yet" ; }
coverage_expunge_paths=""
step_coverage_app() { fatal_error "coverage not set up yet" ; }

step_check() {
    # is this "if" really needed after all ?
    if [ "$out_of_source" ] ; then
        (cd "$build_tree" ; make -j$NCPUS check)
    else
        "${MAKE}" -j$NCPUS check
    fi
    rc=$?
}

step_coverage_more_artifacts() { : ; }
