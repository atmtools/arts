#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Jul  1 10:59:55 2023

@author: richard
"""

import ast
import functools
import os
import re
import sys
import zipfile


INTROFILE = "README.rst"


@functools.cache
def workspace_names():
    """The names of the workspace methods, variables and groups"""
    import pyarts3

    g = pyarts3.arts.globals
    return (
        set(g.workspace_methods().keys()),
        set(g.workspace_variables().keys()),
        set(g.workspace_groups().keys()),
    )


def pyarts_target(path):
    """The documented class or function that a dotted pyarts3 path reaches, and if it is a class

    The path is followed from pyarts3 through its modules to the first class or
    function, whose documented name is the path to it.  What pyarts3 itself
    re-exports, such as Workspace, is documented in the submodule it comes
    from.  Anything else, such as a module or a value, gives None.
    """
    import importlib
    import inspect

    parts = path.split(".")
    obj = importlib.import_module(parts[0])
    for i, part in enumerate(parts[1:], start=2):
        obj = getattr(obj, part, None)
        if obj is None:
            return None
        if inspect.ismodule(obj):
            continue
        if not (isinstance(obj, type) or callable(obj)):
            return None

        name = ".".join(parts[:i])
        if i == 2:
            # Only modules that are already imported, so that none is imported for this
            homes = sorted(
                m for m, mod in list(sys.modules.items())
                if m.count(".") == 1 and m.startswith("pyarts3.") and getattr(mod, part, None) is obj
            )
            if not homes:
                return None
            name = f"{homes[0]}.{part}"
        return name, isinstance(obj, type)
    return None


def used_names(source):
    """The workspace methods and variables, and the pyarts3 classes and functions, that the source uses

    Workspaces are the names assigned from a call of Workspace, and "ws".  The
    pyarts3 names are found through how the source imports pyarts3 or its
    modules, also when such a module is assigned to a name.
    """
    tree = ast.parse(source)

    # Local names of pyarts3 paths
    alias = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name.split(".")[0] == "pyarts3":
                    if a.asname:
                        alias[a.asname] = a.name
                    else:
                        alias[a.name.split(".")[0]] = "pyarts3"
        elif isinstance(node, ast.ImportFrom) and (node.module or "").split(".")[0] == "pyarts3":
            for a in node.names:
                alias[a.asname or a.name] = f"{node.module}.{a.name}"

    def dotted(node):
        """The pyarts3 path of a name or attribute chain, if it is one"""
        attrs = []
        while isinstance(node, ast.Attribute):
            attrs.append(node.attr)
            node = node.value
        if isinstance(node, ast.Name) and node.id in alias:
            return ".".join([alias[node.id], *reversed(attrs)])
        return None

    ws_alias = {"ws"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            targets = {t.id for t in node.targets if isinstance(t, ast.Name)}
            call = node.value.func if isinstance(node.value, ast.Call) else None
            if call is not None and (getattr(call, "attr", None) == "Workspace" or getattr(call, "id", None) == "Workspace"):
                ws_alias |= targets
            elif (path := dotted(node.value)) is not None:
                alias |= dict.fromkeys(targets, path)

    on_ws = set()
    targets = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) and node.value.id in ws_alias:
            on_ws.add(node.attr)
        elif isinstance(node, (ast.Attribute, ast.Name)) and (path := dotted(node)) is not None:
            if (target := pyarts_target(path)) is not None:
                targets.add(target)

    methods, variables, groups = workspace_names()
    group_paths = {f"pyarts3.arts.{x}" for x in groups}
    return {
        "Workspace methods": ("meth", {f"pyarts3.workspace.Workspace.{x}" for x in on_ws & methods}),
        "Workspace variables": ("attr", {f"pyarts3.workspace.Workspace.{x}" for x in on_ws & variables}),
        "Workspace groups": ("class", {x for x, cls in targets if cls and x in group_paths}),
        "Other classes": ("class", {x for x, cls in targets if cls and x not in group_paths}),
        "Functions": ("func", {x for x, cls in targets if not cls}),
    }


def used_names_rst(source):
    """Links to the workspace and pyarts3 names that the source uses"""
    out = ""
    for kind, (role, names) in used_names(source).items():
        if names:
            links = ", ".join(f":{role}:`~{x}`" for x in sorted(names, key=str.lower))
            out += f"- {kind}: {links}\n"
    return f".. rubric:: Used in this example\n\n{out}\n" if out else ""


def number_respecting_sort(s):
    m = re.match(r"\d+(\.\d+)?", s)
    return (0, float(m.group())) if m else (1, s.lower())


def title_to_heading(title):
    # Build-setting tags (see ArtsTestcases.cmake) are not part of the title
    title = re.sub(r"(\.(nolgpl|sht|tmatrix))+$", "", title)
    pos = title.rfind(".")
    if pos == -1:
        ret = title[0].upper() + title[1:]
    else:
        ret = title[pos + 1].upper() + title[pos + 2 :]
    ret = re.sub(r"^(\d+)-", r"", ret)
    m = re.match(r"^\d+\. ", ret)
    if m:
        pos = len(m.group(0))
        ret = ret[:pos] + ret[pos].upper() + ret[pos + 1 :]
    else:
        ret = ret[0].upper() + ret[1:]
    return ret.replace("-", " ")


def all_files(path):
    """Returns a dict of all files in the path as a list and all folders as a dict"""
    out = {path: []}

    for file in os.listdir(path):
        full_path = os.path.join(path, file)
        if os.path.isdir(full_path):
            out[file] = all_files(full_path)
        else:
            out[path].append(file)

    return out


def filename_from_path(path, prefix, save_path, fileending, suffix):
    prefix = os.path.normpath(prefix) + os.path.sep
    path = path.removeprefix(prefix).removesuffix(suffix) + fileending
    path = path.replace(os.path.sep, ".")
    return os.path.join(save_path, path)


class rst:
    def __init__(self, str):
        self.str = str


def pyrst(str):
    if str.endswith(".py"):
        stem = str.removesuffix(".py")
    elif str.endswith(".rst"):
        stem = str.removesuffix(".rst")
    return stem + ".py", stem + ".rst"


def combine_rstpy(rsts, pyfiles, out=None):
    out = []

    if INTROFILE in rsts:
        rsts.remove(INTROFILE)
        out.append([INTROFILE, None])

    while len(rsts) != 0 or len(pyfiles) != 0:
        if len(rsts) == 0:
            file = pyfiles[0]
        elif len(pyfiles) == 0:
            file = rsts[0]
        else:
            file = rsts[0] if rsts[0] < pyfiles[0] else pyfiles[0]

        py, rst = pyrst(file)

        haspy = pyfiles.count(py) == 1
        hasrst = rsts.count(rst) == 1
        out.append([rst if hasrst else None, py if haspy else None])

        if haspy:
            pyfiles.remove(py)
        if hasrst:
            rsts.remove(rst)

    return out


def from_list(lst, path, save_path, with_plots):
    """Converts a list of paths to rst string"""

    assert isinstance(lst, list), "Expected a list of paths"

    # Gather all RSTs
    rsts = [item for item in lst if item.endswith(".rst")]
    rsts.sort(key=number_respecting_sort)

    # Gather all python files
    pyfiles = [item for item in lst if item.endswith(".py")]
    pyfiles.sort(key=number_respecting_sort)

    otherfiles = [
        item
        for item in lst
        if item.endswith(".xml") or item.endswith(".bin") or item.endswith(".nc") or item.endswith(".txt")
    ]

    # E.g., if it is a test-data folder, we can have no files
    if len(rsts) == 0 and len(pyfiles) == 0:
        return None

    # Combine RST and Python files
    files = combine_rstpy(rsts, pyfiles)

    heading = title_to_heading(os.path.basename(os.path.normpath(path)))
    out = f"{heading}\n{'=' * len(heading)}\n\n"

    for item in files:
        rstf, py = item

        if len(files) > 1 and rstf != INTROFILE:
            heading = title_to_heading(
                rstf.removesuffix(".rst") if rstf else py.removesuffix(".py")
            )
            out += f"{heading}\n{'-' * len(heading)}\n\n"

        if rstf:
            with open(os.path.join(path, rstf), "r") as f:
                out += f.read() + "\n"
            if rstf == INTROFILE:
                out += """.. contents::
   :depth: 1
   :local:
   :backlinks: none

"""
            else:
                # If an example needs input files, create download links and
                # a zip file if more than one file is needed
                rstf_prefix = rstf.split("-")[0]
                inputfiles = sorted(
                    [
                        otherfile
                        for otherfile in otherfiles
                        if otherfile.startswith(rstf_prefix)
                    ]
                )
                if len(inputfiles):
                    out += f"This example requires the following input file{'s' if len(inputfiles) > 1 else ''}:\n\n"
                    out += "* " + ", ".join(
                        [
                            f":download:`{inputfile} <{os.path.relpath(os.path.join(path, inputfile), start=save_path)}>`"
                            for inputfile in inputfiles
                        ]
                    )
                    if len(inputfiles) > 1:
                        zip_name = os.path.splitext(rstf)[0] + "-inputfiles.zip"
                        zip_fullpath = os.path.join(save_path, zip_name)
                        with zipfile.ZipFile(
                            zip_fullpath, "w", zipfile.ZIP_DEFLATED
                        ) as zipf:
                            for inputfile in inputfiles:
                                zipf.write(
                                    os.path.join(path, inputfile), arcname=inputfile
                                )
                        out += f"\n* All inputfiles in one zip file: :download:`{zip_name} <{zip_name}>`"
                    out += "\n\n"

        if py:
            with open(os.path.join(path, py), "r") as pyfile:
                source = pyfile.read()

            if with_plots:
                out += f".. plot:: {os.path.relpath(os.path.join(path, py), start=save_path)}\n"
                out += "    :include-source:\n\n"
            else:
                out += f".. code-block:: python\n"
                out += "    :linenos:\n\n"
                for line in source.split("\n"):
                    out += f"    {line}\n"

            out += "\n" + used_names_rst(source)

    return rst(out)


def generate_texts(paths, save_path, with_plots=False):
    out = {}

    for path in paths:
        assert path not in out, f"{path} in {list(out.keys())}"

        data = paths[path]

        if isinstance(data, dict):
            x = generate_texts(data, save_path, with_plots)
            if len(x) != 0:
                out[path] = x
        elif isinstance(data, list):
            x = from_list(data, path, save_path, with_plots)

            if x is not None:
                out[path] = x
        else:
            assert False, "Unexpected data type in paths: " + str(type(data))

    return out


def generate_filetrees(paths, corepath):
    out = {corepath: []}
    for path in paths:
        data = paths[path]

        if isinstance(data, dict):
            out[corepath].append(path)
            x = generate_filetrees(data, os.path.join(corepath, path))
            if x is not None:
                out[path] = x

    if len(out) == 1 and len(out[corepath]) == 0:
        return None
    out[corepath].sort()
    return out


def filetrees_to_toctrees(filetree, arts_path):
    out = {}

    for path in filetree:
        assert path not in out, f"{path} in {list(out.keys())}"
        data = filetree[path]

        if isinstance(data, dict):
            out[path] = filetrees_to_toctrees(data, arts_path)
        elif isinstance(data, list):
            text = ".. toctree::\n"
            text += "   :maxdepth: 2\n\n"
            for item in sorted(data, key=number_respecting_sort):
                text += f"   {filename_from_path(path + '.' + item, arts_path, '', '', '')}\n"
            out[path] = rst(text)

    return out


def flatten_map(d):
    out = {}
    for key in d:
        assert key not in out, f"Duplicate key {key} in flatten_map"

        data = d[key]
        if isinstance(data, dict):
            v = flatten_map(data)
            for k in v:
                assert k not in out, f"Duplicate key {k} in flatten_map"
                out[k] = v[k]
        else:
            out[key] = data

    return out


def generate_docfiles(flat_toc, flat_txt, arts_path, save_path):
    for key in flat_txt:
        data = flat_txt[key]

        if isinstance(data, rst):
            extr = rst("")

            if key in flat_toc:
                extr = flat_toc[key]
                del flat_toc[key]

            test = data.str + "\n" + extr.str + "\n"
            with open(
                filename_from_path(key, arts_path, save_path, ".rst", ".py"), "w"
            ) as f:
                f.write(test)
        else:
            assert False, "Unexpected data type in flat_text: " + str(type(data))

    for key in flat_toc:
        data = flat_toc[key]

        assert isinstance(data, rst), "Expected rst type in flat_toc, got " + str(
            type(data)
        )

        with open(
            filename_from_path(key, arts_path, save_path, ".rst", ".py"), "w"
        ) as f:
            f.write(data.str)


if __name__ == "__main__":
    arts_path = sys.argv[1]
    save_path = sys.argv[2]
    with_plots = True if len(sys.argv) >= 4 and sys.argv[3] == "plots" else False
    examplepath = os.path.join(arts_path, "examples")

    files = all_files(examplepath)
    text = generate_texts(files, save_path, with_plots)
    filetrees = generate_filetrees(files, examplepath)
    toctrees = filetrees_to_toctrees(filetrees, arts_path)

    generate_docfiles(flatten_map(toctrees), flatten_map(text), arts_path, save_path)
