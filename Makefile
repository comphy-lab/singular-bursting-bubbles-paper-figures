# make figures    all figures and Table 1, into output/      make -j4 figures    four at a time
# make figure05   one figure                                 make table1         the table
# make compare    output/ against manuscript/                make check          records.csv and pins.lock
RUN ?= uv run --frozen python
export OMP_NUM_THREADS ?= 1

FOLDERS := $(sort $(wildcard fig[0-9][0-9]-*))
NUMBERS := $(foreach f,$(FOLDERS),figure$(subst fig,,$(firstword $(subst -, ,$(f)))))

.PHONY: figures $(NUMBERS) table1 compare check clean
figures: $(NUMBERS) table1

$(NUMBERS): figure%:
	$(RUN) $(wildcard fig$*-*)/plot.py

table1:
	$(RUN) table1-cone-angle/table.py

compare:
	$(RUN) tools/compare.py

check:
	-@$(RUN) tools/check.py

clean:
	rm -rf output
