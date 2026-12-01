"""Usage: run_windows.py <merged library> <directory that contains TBB>"""
import os
import pathlib
import subprocess
import sys
import tempfile

library = pathlib.Path(sys.argv[1]).resolve()
tbb = pathlib.Path(sys.argv[2]).resolve()
source_dir = pathlib.Path(__file__).resolve().parent
include_dir = source_dir.parents[2] / "include"


def find(pattern):
    result = list(tbb.rglob(pattern))
    if not result:
        sys.exit(f"{pattern} not found in {tbb}")
    return result[0]


tbb_include = find("tbb/parallel_for.h").parents[1]
tbb_lib = find("tbb12.lib").parent
tbb_dll = find("tbb12.dll").parent
env = {**os.environ, "PATH": str(tbb_dll) + os.pathsep + os.environ["PATH"]}

with tempfile.TemporaryDirectory() as out:
    def run(*command):
        print(*command, flush=True)
        subprocess.run(list(map(str, command)), cwd=out, env=env, check=True)

    flags = ["/nologo", "/std:c++20", "/EHsc", "/O2", "/MD", "/permissive-", "/c"]
    run("cl", *flags, f"/I{tbb_include}", source_dir / "other.cpp")
    run("cl", *flags, "/DMT_KAHYPAR_BUILD_STATIC", f"/I{include_dir}", source_dir / "main.cpp")
    # whether a clash becomes apparent might depend on the order
    for order in [["other.obj", "main.obj", library], ["main.obj", library, "other.obj"]]:
        run("link", "/nologo", "/out:test.exe", *order, f"/LIBPATH:{tbb_lib}", "tbb12.lib", "tbbmalloc.lib",
            "advapi32.lib", "shell32.lib")
        run(pathlib.Path(out) / "test.exe")
