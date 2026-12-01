from __future__ import annotations

import shutil
import subprocess
from pathlib import Path


def check_minimap2(executable: str) -> str:
    path = shutil.which(executable)
    if path is None:
        raise RuntimeError(
            f"minimap2 executable {executable!r} was not found. Install minimap2 "
            "from Bioconda, pass --minimap2-bin, or disable the requested "
            "read-mapping stage."
        )
    result = subprocess.run(
        [path, "--version"], capture_output=True, text=True, check=False
    )
    detail = f"{result.stdout}\n{result.stderr}".lower()
    if result.returncode or not detail.strip():
        raise RuntimeError(f"Could not run minimap2 at {path}")
    return path


def build_minimap2_map_command(
    reference_path: str | Path,
    reads_path: str | Path,
    threads: int,
    executable: str = "minimap2",
    preset: str | None = None,
) -> list[str]:
    command = [executable, "-a", "-t", str(threads)]
    if preset:
        command.extend(["-x", preset])
    command.extend([str(reference_path), str(reads_path)])
    return command


def run_minimap2_command(
    command: list[str], stage: str, stdout_path: Path | None = None
) -> None:
    if stdout_path is None:
        result = subprocess.run(command, capture_output=True, text=True, check=False)
    else:
        with stdout_path.open("w") as output:
            result = subprocess.run(
                command,
                stdout=output,
                stderr=subprocess.PIPE,
                text=True,
                check=False,
            )
    if result.returncode:
        detail = (result.stderr or result.stdout or "").strip()
        raise RuntimeError(
            f"minimap2 {stage} failed (exit {result.returncode}): {detail}"
        )
