"""pvcdo: NetCDF viewer and self-contained command-line data operators.

No CDO or NCO installation is needed or used.

  pvcdo [file ...]                        open the viewer
  pvcdo [-O] [-f nc|nc4|grb2|tif] OPERATOR[,params] [-OPERATOR ...] infile... [outfile]
  pvcdo [-O] -v VARS | -d DIM,MIN,MAX in out        subset
  pvcdo [-O] in1 in2 [...] out                      concatenate records
  pvcdo [-O] -a DIM,... in out                      average over dimensions
  pvcdo [-O] -s "new=expression" in out             arithmetic
  pvcdo [-O] -a att,var,mode,type,value in [out]    edit attributes

Other tools are called by name:
  pvcdo ncra|nces|ncecat|ncdiff|ncbo|ncflint|ncrename|ncpdq ...

  pvcdo -h file                           header like ncdump -h (NetCDF, HDF5, GRIB, GeoTIFF, CSV, TXT)
  pvcdo head|tail [N] file ...            first / last N rows, lines or values (default 10)
  pvcdo [-O] -of NetCDF|nc4|GTiff|Zarr in out    translate, like gdal_translate
  pvcdo -f nc copy in.grib|tif|csv|h5 out.nc     the same, as an operator
  pvcdo ncdump [-h] [-c] [-v VARS] file   CDL listing (NetCDF-3, NetCDF-4, HDF5)
  pvcdo sinfo|info file.nc                structure / statistics, in CDO's layout
  pvcdo -outputtab,date,value -remapnn,lon=38.5_lat=13.5 in.nc > point.txt

  pvcdo --operators          list the operators
  pvcdo --version            show the version
  pvcdo TOOL --help          options of one tool, e.g. pvcdo ncwa --help
"""
from __future__ import annotations

import difflib
import glob
import os
import shlex
import sys
import time

import pvcdo_cdo
import pvcdo_io
import pvcdo_nco
from pvcdo_io import ToolError

GUI_OPTIONS = ("--lazy", "--max-mb", "--no-fast-exit")
OUTPUT_SUFFIXES = (".nc", ".nc4", ".cdf", ".zarr")
ATT_MODES = ("a", "c", "d", "m", "o")


def _is_operator(token) -> bool:
    return token.lstrip("-").split(",")[0] in pvcdo_cdo.OPERATORS


def _option_values(argv, flag):
    """Values given to a short option, written '-a X' or '-aX'."""
    values = []
    for i, token in enumerate(argv):
        if token == flag and i + 1 < len(argv):
            values.append(argv[i + 1])
        elif token.startswith(flag) and len(token) > 2:
            values.append(token[2:])
    return values


def _has(argv, *flags) -> bool:
    return any(t.split("=")[0] in flags or (not t.startswith("--") and t[:2] in flags) for t in argv)


def _is_attribute_spec(text) -> bool:
    parts = text.split(",", 4)
    return len(parts) == 5 and parts[2] in ATT_MODES and parts[3] in ("", "c", "f", "d", "i", "l", "s", "b")


def _tool_from_options(argv) -> str:
    """Which NCO-style tool do these options belong to?"""
    if _has(argv, "-s"):
        return "ncap2"
    averaging = _option_values(argv, "-a")
    if averaging:
        specs = [_is_attribute_spec(v) for v in averaging]
        if all(specs):
            return "ncatted"
        if any(specs):
            raise ToolError("cannot mix attribute edits and dimension names in -a")
        return "ncwa"
    for flags, tool in ((("--op_typ",), "ncbo"), (("-u",), "ncecat"), (("-w",), "ncflint")):
        if _has(argv, *flags):
            return tool
    if _has(argv, "-y"):
        raise ToolError("-y is ambiguous: name the tool (pvcdo ncra|nces|ncbo ...)")
    return "ncks"


def route(argv):
    """Classify a command line: ('gui'|'help'|'operators', None, argv) or ('cdo'|'nco', tool, args)."""
    argv = list(argv)
    if not argv:
        return "gui", None, argv
    if argv[0] == "-h" and len(argv) == 2 and not argv[1].startswith("-") and os.path.exists(argv[1]):
        return "dump", None, ["-h", argv[1]]                # pvcdo -h file.nc  =  ncdump -h file.nc
    if argv[0] in ("-h", "--help"):
        return "help", None, argv
    if argv[0] == "--version":
        return "version", None, argv
    if argv[0] == "ncdump":
        return "dump", None, argv[1:]
    if argv[0] == "--operators":
        return "operators", None, argv
    if any(t.split("=")[0] in GUI_OPTIONS for t in argv):
        return "gui", None, argv

    if argv[0] in ("head", "tail"):
        return "head", argv[0], argv[1:]
    if ("-of" in argv or "gdal_translate" in argv[:2]) and not set(argv) & set(pvcdo_nco.TOOLS):
        if "gdal_translate" in argv:                    # -O may come before the name
            argv.remove("gdal_translate")
            argv.insert(0, "gdal_translate")
        return "cdo", None, argv

    # leading switches shared by both styles
    i = 0
    while i < len(argv) and argv[i] in ("-O", "-A", "-h", "-4", "-3", "-f"):
        i += 2 if argv[i] == "-f" else 1
    lead, rest = argv[:i], argv[i:]
    if not rest:
        raise ToolError("nothing to do (see pvcdo --help)")
    first = rest[0]

    if first == "cdo":                                  # optional prefix
        return "cdo", None, lead + rest[1:]
    if first in pvcdo_nco.TOOLS:
        return "nco", first, lead + rest[1:]
    if _is_operator(first):
        return "cdo", None, argv
    if any(t.startswith("-") for t in rest):
        if first.startswith("-") and len(first.split(",")[0]) > 3 and not first.startswith("--"):
            known = first[:2] in ("-v", "-d", "-a", "-s", "-w", "-y", "-u", "-o", "-x", "-m", "-M", "-H")
            if not known:
                raise ToolError(_unknown(first.lstrip("-")))
        if "-f" in lead:
            raise ToolError("-f is only available with operators")
        return "nco", _tool_from_options(argv), argv

    # only file names left
    if not os.path.exists(first):
        raise ToolError(_unknown(first))
    if lead:                                            # e.g. -O in1 in2 out
        if "-f" in lead:
            raise ToolError("-f is only available with operators")
        return "nco", "ncrcat" if len(rest) >= 3 else "ncks", argv
    if len(argv) >= 3 and argv[-1].lower().endswith(OUTPUT_SUFFIXES):
        if not os.path.exists(argv[-1]):
            return "nco", "ncrcat", argv
        print(f"pvcdo: all files exist, opening them in the viewer "
              f"(to concatenate over {argv[-1]}, add -O)", file=sys.stderr)
    return "gui", None, argv


def _unknown(word) -> str:
    name = word.split(",")[0]
    close = difflib.get_close_matches(name, [*pvcdo_cdo.OPERATORS, *pvcdo_nco.TOOLS], n=3)
    hint = f"; did you mean {', '.join(close)}?" if close else " (see pvcdo --operators)"
    return f"'{name}' is not an operator or an existing file{hint}"


def expand_wildcards(argv):
    """cmd.exe and PowerShell pass *.nc through unexpanded; do what a Unix shell does."""
    out = []
    for i, token in enumerate(argv):
        is_value = i and argv[i - 1] in ("-s", "-a", "-d", "-v")
        if not is_value and not token.startswith("-") and any(c in token for c in "*?[") \
                and not os.path.exists(token):
            out.extend(sorted(glob.glob(token)) or [token])
        else:
            out.append(token)
    return out


def run(argv):
    """Run a data command. Returns an exit status, or None if the viewer should open."""
    argv = list(argv)
    label = "pvcdo"
    try:
        kind, tool, args = route(argv)
        if kind == "gui":
            return None
        if kind == "help":
            print(__doc__)
            return 0
        if kind == "version":
            print(f"pvcdo {pvcdo_io.VERSION}")
            return 0
        if kind == "operators":
            print(pvcdo_cdo.usage())
            print("\nTools:\n" + pvcdo_nco.usage() + "\n  ncdump    list a file as CDL (also: pvcdo -h file.nc)")
            return 0
        if kind == "dump":
            import pvcdo_dump
            return pvcdo_dump.run(args)
        if kind == "head":
            import pvcdo_text
            return pvcdo_text.head(args, tail=tool == "tail")
        history = f"{time.ctime()}: pvcdo {shlex.join(argv)}"
        if kind == "cdo":
            return pvcdo_cdo.run(args, history)
        label = f"pvcdo {tool}"
        return pvcdo_nco.run(tool, args, history)
    except ToolError as exc:
        print(f"{label}: {exc}", file=sys.stderr)
        return 1
    except (OSError, ValueError, ImportError) as exc:
        print(f"{label}: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1
    finally:
        pvcdo_io.close_all()                                # files that were read on demand


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else list(argv)
    for stream in (sys.stdout, sys.stderr):          # unusual characters on old consoles
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(errors="replace")
    if sys.platform == "win32":
        argv = expand_wildcards(argv)
    status = run(argv)
    if status is None:
        try:
            import pvcdo
        except ImportError as exc:
            print(f"pvcdo: the viewer cannot start ({exc}).\n"
                  "Install its parts with:\n"
                  f'  "{sys.executable}" -m pip install PySide6 matplotlib imageio-ffmpeg\n'
                  "or run the installer again without --cli-only. See INSTALL.md.\n"
                  "Command-line use: pvcdo --help", file=sys.stderr)
            return 1
        return pvcdo.main(argv)
    return status


if __name__ == "__main__":
    sys.exit(main())
