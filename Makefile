.PHONY: test lint check

test:
	pytest -v --cov=dna_storage_codec --cov-report=term

lint:
	ruff check .

check: lint test
