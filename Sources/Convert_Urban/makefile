#===============================================================================
#
#   Convert_Urban Makefile
#
#   Convert_Urban is Convert with the urban version of Insert_Buildings.
#   All the other sources are symbolic links to ../Convert, and the
#   makefile used for compilation is generated from ../Convert/makefile,
#   so fixes in Convert get here automatically.  Only the sources which
#   are real files in this directory (Convert_Mod/Insert_Buildings.f90)
#   replace those of Convert.
#
#   Usage and options are the same as for Convert (see ../Convert/makefile)
#
#-------------------------------------------------------------------------------

# Make links to sources which appeared in ../Convert/Convert_Mod since
# this directory was created (real files here are never overwritten)
LINKED := $(shell for f in ../Convert/Convert_Mod/*.f90; do        \
                    b=$$(basename $$f);                            \
                    [ -e Convert_Mod/$$b ] ||                      \
                    ln -s ../../Convert/Convert_Mod/$$b Convert_Mod/$$b; \
                  done)

# Makefile of Convert, with the name of the program changed
include .makefile_convert

.makefile_convert: ../Convert/makefile makefile
	@sed 's/^PROGRAM_NAME = Convert$$/PROGRAM_NAME = Convert_Urban/' $< > $@
	@grep -q '^PROGRAM_NAME = Convert_Urban$$' $@ ||  \
	  (echo "# Couldn't set the program name in $@"; rm -f $@; exit 1)
