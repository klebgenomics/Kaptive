import os
import sys

# Disable ANSI colors before importing kaptive.cli (which evaluates Colors.ENABLED at import time)
os.environ["NO_COLOR"] = "1"
sys.argv[0] = "kaptive"

from kaptive.cli import Cli, Command  # noqa: E402


def _render_subcommands(subcommands: list[Command], heading_level: int = 3) -> str:
    out = ""
    hashes = "#" * heading_level
    for subcmd in subcommands:
        subcmd_name = subcmd.name
        if subcmd.aliases:
            subcmd_name += f" ({', '.join(subcmd.aliases)})"

        out += f"{hashes} {subcmd_name}\n\n"
        if subcmd.description:
            out += f"{subcmd.description.strip()}\n\n"
        out += f"```text\n{subcmd.parser.format_help().strip()}\n```\n\n"
        if subcmd.subcommands:
            out += _render_subcommands(subcmd.subcommands, heading_level=min(heading_level + 1, 6))
    return out


def generate_command_docs(cmd_class: type[Command], output_path: str, category: str, icon: str) -> None:
    cli = Cli()
    cmd = cmd_class()
    cli.add_command(cmd)

    cmd_title = cmd.name
    if cmd.aliases:
        cmd_title += f" ({', '.join(cmd.aliases)})"

    usage_text = cmd.parser.format_help()
    usage = f"```text\n{usage_text.strip()}\n```\n"

    if cmd.subcommands:
        usage += "\n## Subcommands\n\n"
        usage += _render_subcommands(cmd.subcommands, heading_level=3)

    with open(output_path, "w", encoding="utf-8") as doc:
        doc.write(
            f"""---
title: {cmd_title}
author: Tom Stanton
comments: true
tags: [markdown, documentation, web]
icon: {icon}
categories:
  - {category}
---

{cmd.description}

{usage.strip()}
"""
        )


def main() -> None:
    from kaptive.db.cli import Database

    generate_command_docs(Database, "docs/cli/db.md", "Databases", "lucide/database")

    from kaptive.serotyping.cli import Convert, Type

    generate_command_docs(Type, "docs/cli/serotyping.md", "Serotyping", "lucide/syringe")
    generate_command_docs(Convert, "docs/cli/convert.md", "Serotyping", "lucide/arrow-left-right")


if __name__ == "__main__":
    main()
