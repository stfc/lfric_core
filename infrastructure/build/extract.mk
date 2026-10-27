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
candidate_files := $(patsubst $(SOURCE_DIR)/%,%,$(shell find $(SOURCE_DIR) \( -name '*.[Ff]90' -o -name '*.h' \)))
fortran_files = $(filter %.f90,$(candidate_files)) $(patsubst %.F90,%.f90,$(filter %.F90, $(candidate_files)))
header_files = $(addprefix $(WORKING)/,$(filter %.h, $(candidate_files)))
.PHONY: files-to-extract
files-to-extract: $(addprefix $(WORKING_DIR)/,$(shell find $(SOURCE_DIR) \( -name '*.[XxFf]90' -o -name '*.h' \) -print | sed "s|$(SOURCE_DIR)/||")) \
                  | $(WORKING_DIR)

.PRECIOUS: $(WORKING_DIR)/%.F90
$(WORKING_DIR)/%.f90: $(SOURCE_DIR)/%.F90 | $(WORKING_DIR)
	$(call MESSAGE,Copying source,$<)
	$(Q)mkdir -p $(dir $@)
	$(Q)cp $< $@

.PRECIOUS: $(WORKING_DIR)/%.f90
$(WORKING_DIR)/%.f90: $(SOURCE_DIR)/%.f90 | $(WORKING_DIR)
	$(call MESSAGE,Copying source,$<)
	$(Q)mkdir -p $(dir $@)
	$(Q)cp $< $@

.PRECIOUS: $(WORKING_DIR)/%.X90
$(WORKING_DIR)/%.X90: $(SOURCE_DIR)/%.X90 | $(WORKING_DIR)
	$(call MESSAGE,Copying source,$<)
	$(Q)mkdir -p $(dir $@)
	$(Q)cp $< $@

.PRECIOUS: $(WORKING_DIR)/%.x90
$(WORKING_DIR)/%.x90: $(SOURCE_DIR)/%.x90 | $(WORKING_DIR)
	$(call MESSAGE,Copying source,$<)
	$(Q)mkdir -p $(dir $@)
	$(Q)cp $< $@

.PRECIOUS: $(WORKING_DIR)/%.nld
$(WORKING_DIR)/%.nld: $(SOURCE_DIR)/%.nld | $(WORKING_DIR)
	$(call MESSAGE,Copying source,$<)
	$(Q)mkdir -p $(dir $@)
	$(Q)cp $< $@

.PRECIOUS: $(WORKING_DIR)/%.h
$(WORKING_DIR)/%.h: $(SOURCE_DIR)/%.h | $(WORKING_DIR)
	$(call MESSAGE,Copying source,$<)
	$(Q)mkdir -p $(dir $@)
	$(Q)cp $< $@

$(WORKING_DIR):
	$(call MESSAGE,Creating,$@)
	$(Q)mkdir -p $@

# Build a set of "-I" arguments as directed...
#
include_args := $(addprefix -I, $(PRE_PROCESS_INCLUDE_DIRS))

# Build a set of "-D" argument for any pre-processor macros
#
macro_args := $(addprefix -D,$(PRE_PROCESS_MACROS))

.PRECIOUS: $(WORKING_DIR)/%.f90
$(WORKING_DIR)/%.f90: $(SOURCE_DIR)/%.F90 | $(WORKING_DIR)
	$(call MESSAGE,Preprocessing source, $<)
	$Qmkdir -p $(dir $@)
	$Q$(FPP) $(FPPFLAGS) $(include_args) $(macro_args) -o $@ $(FPP_INPUT_FLAGS) $<

$(WORKING_DIR)/%.f90: $(WORKING_DIR)/%.F90
	$(call MESSAGE,Preprocessing intermediate, $<)
	$Q$(FPP) $(FPPFLAGS) $(include_args) $(macro_args) -o $@ $(FPP_INPUT_FLAGS) $<

include $(LFRIC_BUILD)/lfric.mk
include $(LFRIC_BUILD)/fortran.mk
-include $(COMPILE_OPTIONS)
