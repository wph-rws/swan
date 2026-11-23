#!/usr/bin/env python3
"""Exercise the complete parallel-hotfile, hcat, and single-hotstart route."""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from reference_check import compare_with_reference  # noqa: E402


def require_file(value: str, description: str) -> Path:
    path = Path(value).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"{description} not found: {path}")
    return path


def run_command(command: list[str], work_directory: Path, description: str) -> None:
    result = subprocess.run(command, cwd=work_directory, check=False)
    if result.returncode:
        raise RuntimeError(
            f"{description} stopped with exit code {result.returncode}; "
            f"inspect {work_directory}"
        )


def run_swan(
    command: list[str], deck: str, work_directory: Path, description: str
) -> None:
    work_directory.mkdir(parents=True, exist_ok=True)
    (work_directory / "INPUT").write_text(deck)
    run_command(command, work_directory, description)
    if not (work_directory / "norm_end").is_file():
        raise RuntimeError(
            f"{description} did not create norm_end; inspect {work_directory}"
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--swan-executable", required=True)
    parser.add_argument("--hcat-executable", required=True)
    parser.add_argument("--work-directory", required=True)
    parser.add_argument("--mpi-exec", required=True)
    parser.add_argument("--mpi-numproc-flag", default="-n")
    parser.add_argument("--mpi-processes", type=int, default=2)
    parser.add_argument(
        "--halo",
        type=int,
        default=3,
        help="number of overlap layers written by the selected parallel scheme",
    )
    parser.add_argument(
        "--reference",
        default="reference",
        help="reference variant for both the cold MPI run and the hotstart route",
    )
    parser.add_argument(
        "--smoke",
        action="store_true",
        help="run only, no regression comparison; does not count as a passed regression test",
    )
    arguments = parser.parse_args()

    try:
        if arguments.mpi_processes < 2:
            raise ValueError("--mpi-processes must be at least 2")
        if arguments.halo < 0:
            raise ValueError("--halo must not be negative")
        swan = require_file(arguments.swan_executable, "SWAN executable")
        hcat = require_file(arguments.hcat_executable, "hcat executable")
        mpi = require_file(arguments.mpi_exec, "MPI launcher")

        source_directory = Path(__file__).resolve().parent.parent / "quick_test"
        base_deck = (source_directory / "quick_test.swn").read_text()
        writer_deck = base_deck.replace(
            "\nSTOP\n", "\nHOTFILE 'quick_hot' FREE\nSTOP\n"
        )
        reader_deck = base_deck.replace(
            "READINP BOTTOM 1.0 'bottom.bot' 3 0 FREE\n",
            "READINP BOTTOM 1.0 'bottom.bot' 3 0 FREE\n"
            "INITIAL HOTSTART SINGLE 'quick_hot' FREE\n",
        )
        if writer_deck == base_deck or reader_deck == base_deck:
            raise RuntimeError("could not add the hotfile commands to the quick-test deck")

        work_directory = Path(arguments.work_directory).expanduser().resolve()
        if work_directory.exists():
            shutil.rmtree(work_directory)
        writer_directory = work_directory / "writer"
        reader_directory = work_directory / "reader"
        for directory in (writer_directory, reader_directory):
            directory.mkdir(parents=True)
            shutil.copy2(source_directory / "bottom.bot", directory / "bottom.bot")

        mpi_command = [
            str(mpi),
            arguments.mpi_numproc_flag,
            str(arguments.mpi_processes),
            str(swan),
        ]
        run_swan(mpi_command, writer_deck, writer_directory, "parallel SWAN writer")
        if arguments.smoke:
            compare_with_reference(
                writer_directory,
                source_directory / arguments.reference,
                ("quick_test_center.tbl", "quick_test_hs.blk"),
                smoke=True,
            )
        else:
            compare_with_reference(
                writer_directory,
                source_directory / arguments.reference,
                ("quick_test_center.tbl", "quick_test_hs.blk"),
            )

        part_files = [
            writer_directory / f"quick_hot-{index:03d}"
            for index in range(1, arguments.mpi_processes + 1)
        ]
        missing = [path.name for path in part_files if not path.is_file()]
        if missing:
            raise RuntimeError(f"parallel SWAN produced no {', '.join(missing)}")

        run_command(
            [str(hcat), "-v", "-h", str(arguments.halo), "quick_hot"],
            writer_directory,
            "hcat",
        )
        combined = writer_directory / "quick_hot"
        if not combined.is_file() or combined.stat().st_size == 0:
            raise RuntimeError("hcat produced no non-empty quick_hot")

        # The upstream route: no arguments, the namelist arg_nml in hcat.nml.
        namelist_directory = work_directory / "namelist"
        namelist_directory.mkdir()
        for part in part_files:
            shutil.copy2(part, namelist_directory / part.name)
        (namelist_directory / "hcat.nml").write_text(
            "&arg_nml\n"
            "basefile = 'quick_hot',\n"
            "free = .true.,\n"
            f"halo = {arguments.halo},\n"
            "verbose = .true.,\n"
            "stomp = .false.\n"
            "/\n"
        )
        run_command([str(hcat)], namelist_directory, "hcat with hcat.nml")
        if (namelist_directory / "quick_hot").read_bytes() != combined.read_bytes():
            raise RuntimeError("hcat with hcat.nml merged the hotfiles differently")

        # Invalid settings and missing parts end hcat with a non-zero exit
        # code, before any output is written (BF-75); upstream ended these
        # cases with exit code 0.
        refused = (
            ("halo", "basefile = 'quick_hot',\nhalo = -1\n", part_files),
            ("no-basefile", "halo = 3\n", part_files),
            ("blank-basefile", "basefile = ' ',\nhalo = 3\n", part_files),
            ("one-part", "basefile = 'quick_hot',\nhalo = 3\n", part_files[:1]),
            ("unterminated", "basefile = 'quick_hot',\nhalo = 3\n", part_files),
        )
        for name, settings, parts in refused:
            refused_directory = work_directory / f"refused-{name}"
            refused_directory.mkdir()
            for part in parts:
                shutil.copy2(part, refused_directory / part.name)
            ending = "" if name == "unterminated" else "/\n"
            (refused_directory / "hcat.nml").write_text(f"&arg_nml\n{settings}{ending}")
            result = subprocess.run([str(hcat)], cwd=refused_directory, check=False,
                                    capture_output=True)
            if result.returncode != 1:
                raise RuntimeError(f"hcat ended with exit code {result.returncode} "
                                   f"for the case {name}, not 1")
            if name != "one-part" and (refused_directory / "quick_hot").exists():
                raise RuntimeError(f"hcat wrote output for the case {name}")

        shutil.copy2(combined, reader_directory / combined.name)
        run_swan([str(swan)], reader_deck, reader_directory, "serial hotstart reader")
        if arguments.smoke:
            compare_with_reference(
                reader_directory,
                Path(__file__).resolve().parent / arguments.reference,
                ("quick_test_center.tbl", "quick_test_hs.blk"),
                smoke=True,
            )
            print("Smoke mode: the hotstart route ran; no regression comparison.")
        else:
            compare_with_reference(
                reader_directory,
                Path(__file__).resolve().parent / arguments.reference,
                ("quick_test_center.tbl", "quick_test_hs.blk"),
            )
            print("Parallel hotfiles were merged, read back, and matched the reference.")

        # Unformatted hotfiles: hcat merges them only through hcat.nml
        # (free = .false.), as upstream; the serial run reads the result.
        binary_writer = work_directory / "binary-writer"
        binary_reader = work_directory / "binary-reader"
        for directory in (binary_writer, binary_reader):
            directory.mkdir()
            shutil.copy2(source_directory / "bottom.bot", directory / "bottom.bot")
        run_swan(mpi_command, writer_deck.replace("'quick_hot' FREE", "'quick_hot' UNF"),
                 binary_writer, "parallel SWAN writer of unformatted hotfiles")
        (binary_writer / "hcat.nml").write_text(
            "&arg_nml\nbasefile = 'quick_hot',\nfree = .false.,\n"
            f"halo = {arguments.halo}\n/\n"
        )
        run_command([str(hcat)], binary_writer, "hcat with free = .false.")
        shutil.copy2(binary_writer / "quick_hot", binary_reader / "quick_hot")
        run_swan([str(swan)], reader_deck.replace("'quick_hot' FREE", "'quick_hot' UNF"),
                 binary_reader, "serial reader of the unformatted hotfile")
        # The text hotfile rounds the spectra and the unformatted one does
        # not, and the reader iterates on from either, so the two routes
        # agree to about 0.2 percent, not to the 0.1 percent of the stored
        # reference. A merge that ignored free = .false. stops with a run-time
        # error on the unformatted parts.
        names = ("quick_test_center.tbl", "quick_test_hs.blk")
        compare_with_reference(binary_reader, reader_directory, names,
                               tolerances={name: 1.0e-2 for name in names},
                               smoke=arguments.smoke)
        print("Unformatted hotfiles were merged through hcat.nml and read back.")

        # A part that ends in the middle of its spectra, or just before its
        # last spectrum, ends hcat with exit code 1 (BF-75). Upstream stopped
        # with exit code 0 on the first when the processes divide the grid
        # along x, never stopped when they divide it along y, and wrote the
        # second as a good hotfile. The grid turned by 90 degrees gives the
        # division along y.
        tall_writer = work_directory / "binary-writer-tall"
        tall_writer.mkdir()
        shutil.copy2(source_directory / "bottom.bot", tall_writer / "bottom.bot")
        tall_deck = (writer_deck.replace("'quick_hot' FREE", "'quick_hot' UNF")
                     .replace("2000.0 1000.0 20 10", "1000.0 2000.0 10 20")
                     .replace("1 1 2000.0 1000.0", "1 1 1000.0 2000.0"))
        if "10 20 CIRCLE" not in tall_deck:
            raise RuntimeError("could not turn the grid of the quick-test deck")
        run_swan(mpi_command, tall_deck, tall_writer, "parallel SWAN writer on the turned grid")
        def cut_in_half(data: bytes) -> bytes:
            return data[: len(data) // 2]

        def cut_last_record(data: bytes) -> bytes:
            # an unformatted sequential record ends with its length in 4 bytes
            length = int.from_bytes(data[-4:], "little")
            return data[: len(data) - length - 8]

        cases = [(f"{how}-{name}", writer, cut)
                 for name, writer in (("along-x", binary_writer), ("along-y", tall_writer))
                 for how, cut in (("half", cut_in_half), ("last-record", cut_last_record))]
        for name, writer, cut in cases:
            truncated = work_directory / f"refused-truncated-{name}"
            truncated.mkdir()
            for index in range(1, arguments.mpi_processes + 1):
                part = writer / f"quick_hot-{index:03d}"
                shutil.copy2(part, truncated / part.name)
            last = truncated / f"quick_hot-{arguments.mpi_processes:03d}"
            last.write_bytes(cut(last.read_bytes()))
            (truncated / "hcat.nml").write_text(
                "&arg_nml\nbasefile = 'quick_hot',\nfree = .false.,\n"
                f"halo = {arguments.halo}\n/\n"
            )
            try:
                result = subprocess.run([str(hcat)], cwd=truncated, check=False,
                                        capture_output=True, timeout=60)
            except subprocess.TimeoutExpired as error:
                raise RuntimeError(f"hcat did not stop on a truncated part ({name})") from error
            if result.returncode != 1:
                raise RuntimeError(f"hcat ended with exit code {result.returncode} "
                                   f"on a truncated part ({name}), not 1")
    except (FileNotFoundError, OSError, RuntimeError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
