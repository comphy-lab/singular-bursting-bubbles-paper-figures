# make figures    all figures and tables, into output/      make -j4 figures    four at a time
# make figure05   one figure                                 make tableA1        one table
# make points     every drawn point of output/ against manuscript/
# make compare    the same as pictures, and the tables          make check          records.csv and pins.lock
RUN ?= uv run --frozen python
export OMP_NUM_THREADS ?= 1

FOLDERS := $(sort $(wildcard fig*-*))
NUMBERS := $(foreach f,$(FOLDERS),figure$(subst fig,,$(firstword $(subst -, ,$(f)))))

TABLES := $(foreach f,$(sort $(wildcard table*-*)),$(firstword $(subst -, ,$(f))))

.PHONY: figures $(NUMBERS) $(TABLES) points compare check clean
figures: $(NUMBERS) $(TABLES)

$(NUMBERS): figure%:
	$(RUN) $(wildcard fig$*-*)/plot.py

$(TABLES): table%:
	$(RUN) $(wildcard table$*-*)/table.py

points:
	$(RUN) tools/compare_points.py

compare:
	$(RUN) tools/compare.py

check:
	@$(RUN) tools/check.py

clean:
	rm -rf output
