##############################################################################
# Copyright (c) 2017,  Met Office, on behalf of HMSO and Queen's Printer
# For further details please refer to the file LICENCE which you
# should have received as part of this distribution.
##############################################################################
# Some content in this file was generated or refactored with assistance from
# - Met Office GitHub Copilot Enterprise (Claude Opus 5.5); PR #514.
#
# Run this make file to copy a source tree from SOURCE_DIR to WORKING_DIR
#
# Environment variables which affect this script:
#
# SOURCE_DIR: Where to look for files.
# WORKING_DIR: Where intermediate files end up.
# PRE_PROCESS_INCLUDE_DIRS: Space separated list of directories to search for
#                           inclusions.
# PRE_PROCESS_MACROS: Space separated list of macro definitions in the form
#                     NAME[=MACRO] to be passed to the compiler.
#
.PHONY: files-to-extract
files-to-extract: $(addprefix $(WORKING_DIR)/,$(shell find $(SOURCE_DIR) \( -name '*.[XxFf]90' -o -name '*.h' \) -print | sed "s|$(SOURCE_DIR)/||")) \
                  | $(WORKING_DIR)

define copy_source
.PRECIOUS: $(WORKING_DIR)/%$(1)
$(WORKING_DIR)/%$(1): $(SOURCE_DIR)/%$(1) | $(WORKING_DIR)
	$$(call MESSAGE,Copying source,$$<)
	$$(Q)mkdir -p $$(dir $$@)
	$$(Q)cp $$< $$@
endef

$(foreach extension,.F90 .f90 .X90 .x90 .nld .h,\
  $(eval $(call copy_source,$(extension))))

$(WORKING_DIR):
	$(call MESSAGE,Creating,$@)
	$(Q)mkdir -p $@


include $(LFRIC_BUILD)/lfric.mk
