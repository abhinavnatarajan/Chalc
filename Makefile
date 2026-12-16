# This makefile is used to build chalc, generate type stubs, and build docs/packages.
# Put install first so that "make" without argument builds the editable package, stubs, and lockfiles.
install: dev stubs lock

dev: # install editable project + dev/docs/test dependencies
	uv sync --verbose --group dev --group docs --group test --no-progress

upgrade: # update project dependencies
	uv sync -U --group dev --group docs --group test --verbose --no-progress

lock: # update lockfiles
	uv lock
	uv export --locked --format pylock.toml --group dev --group docs --group test -o pylock.toml --quiet

wheel: stubs lock # build the project wheel
	uv build --no-progress --verbose --wheel

sdist: # build source distribution
	uv build --no-progress --verbose --sdist

tests: # run tests without requiring GUDHI
	uv run --group test pytest

tests-gudhi: # include the optional GUDHI comparisons
	uv run --group test-gudhi pytest

stubs: dev # stubs
	@echo 'Generating stubs for chalc.chromatic'
	uv run python -m pybind11_stubgen chalc.chromatic --numpy-array-use-type-var --output-dir ./src
	@echo 'Generating stubs for chalc.filtration'
	uv run python -m pybind11_stubgen chalc.filtration --numpy-array-use-type-var --output-dir ./src
	@echo 'Generating stubs for chalc.multiparameter._core'
	uv run python -m pybind11_stubgen chalc.multiparameter._core --numpy-array-use-type-var --output-dir ./src

docs: stubs
	$(MAKE) -C docs html

all: install wheel sdist docs

clean:
	rm -f src/chalc/chromatic.pyi src/chalc/filtration.pyi src/chalc/multiparameter/_core.pyi
	rm -rf docs/build docs/source/autoapi
	rm -rf build dist _skbuild
	-uv pip uninstall chalc

.PHONY: install dev upgrade lock wheel sdist tests tests-gudhi stubs docs all clean
