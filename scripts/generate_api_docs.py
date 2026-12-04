from pathlib import Path

src_dir = Path("src/kaptive")
docs_api_dir = Path("docs/reference")
docs_api_dir.mkdir(parents=True, exist_ok=True)

for py_file in sorted(src_dir.rglob("*.py")):
    rel_path = py_file.relative_to(src_dir)
    if any(part.startswith("_") and part != "__init__" for part in rel_path.with_suffix("").parts):
        continue
    module_parts = ["kaptive", *rel_path.with_suffix("").parts]
    if module_parts[-1] == "__init__":
        module_parts.pop()
    module_name = ".".join(module_parts)

    md_file_path = docs_api_dir / rel_path.with_suffix(".md")
    if md_file_path.name == "__init__.md":
        md_file_path = md_file_path.with_name("index.md")

    md_file_path.parent.mkdir(parents=True, exist_ok=True)
    md_file_path.write_text(f"# {module_name}\n\n::: {module_name}\n", encoding="utf-8")
    print(f"Created {md_file_path} for {module_name}")
