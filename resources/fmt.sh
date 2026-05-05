py_files="$(git ls-files '*.py' || true)"
snake_files="$(git ls-files Snakefile || true; git ls-files '*.smk' || true)"
yaml_files="$(git ls-files '*.yaml' '*.yml' || true)"

if [ -n "$snake_files" ]; then
  echo "Running snakefmt on:" $snake_files
  snakefmt $snake_files
fi

if [ -n "$py_files" ]; then
  echo "Running ruff format on:" $py_files
  ruff format $py_files
  echo "Running black on:" $py_files
  black $py_files
fi

if [ -n "$yaml_files" ]; then
  echo "Running yamllint on:" $yaml_files
  yamllint -f parsable $yaml_files
fi

echo "format-check completed."
