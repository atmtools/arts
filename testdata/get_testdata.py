import logging
import os
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
from html.parser import HTMLParser

if os.environ.get("DEBUG_DOWNLOADING") is not None:
    import http.client

    http.client.HTTPConnection.debuglevel = 1

    logging.basicConfig(
        level=logging.DEBUG, format="%(asctime)s %(levelname)s %(message)s"
    )
else:
    logging.basicConfig(level=logging.INFO, format="%(message)s")

# Seconds. Applies per socket operation for urllib and to the whole git call.
NETWORK_TIMEOUT = 600


def download_file(url, destination, nretry=1):
    """Download a file from a URL to a destination file."""
    backoff_factor = 1
    status_forcelist = [500, 502, 503, 504]

    for attempt in range(nretry + 1):
        try:
            req = urllib.request.Request(url)
            with urllib.request.urlopen(req, timeout=NETWORK_TIMEOUT) as response:
                with open(destination, "wb") as file:
                    while True:
                        chunk = response.read(8192)
                        if not chunk:
                            break
                        file.write(chunk)
            return True
        except urllib.error.HTTPError as err:
            if err.code in status_forcelist and attempt < nretry:
                time.sleep(backoff_factor * (2**attempt))
                continue
            logging.error(f"Download failed: {err}")
            return False
        except urllib.error.URLError as err:
            if attempt < nretry:
                time.sleep(backoff_factor * (2**attempt))
                continue
            logging.error(f"Download failed: {err}")
            return False
        except Exception as err:
            logging.error(f"Download failed: {err}")
            return False
    return False


class SVNIndexParser(HTMLParser):
    """Parse Apache SVN directory listing HTML for file links."""

    def __init__(self):
        super().__init__()
        self.entries = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            attrs_dict = dict(attrs)
            href = attrs_dict.get("href", "")
            if (
                href != "../"
                and "?" not in href
                and "#" not in href
                and "://" not in href
            ):
                self.entries.append(href)


def list_svn_dir(url):
    """Return list of entry names from an SVN directory listing URL."""
    index_url = url if url.endswith("/") else (url + "/")
    try:
        req = urllib.request.Request(index_url)
        with urllib.request.urlopen(req, timeout=NETWORK_TIMEOUT) as response:
            html = response.read().decode("utf-8", errors="replace")
    except Exception as e:
        logging.warning(f"Failed to list SVN directory {index_url}: {e}")
        return None

    parser = SVNIndexParser()
    parser.feed(html)
    return parser.entries


def list_directory_svn(svn_base_url, path):
    """Recursively list files under a directory via SVN HTML fallback."""
    url = svn_base_url + path
    entries = list_svn_dir(url)
    if entries is None:
        return None

    files = []
    for entry in entries:
        if entry.endswith("/"):
            subfiles = list_directory_svn(svn_base_url, path + entry)
            if subfiles is None:
                return None
            files.extend(subfiles)
        else:
            files.append(path + entry)
    return files


def item_exists(rel_path, basedir):
    """Check whether a file list entry is already present below basedir."""
    path = os.path.join(basedir, rel_path.rstrip("/"))
    if rel_path.endswith("/"):
        return os.path.isdir(path)
    return os.path.exists(path)


def run_git(args, cwd=None, stdin=None, timeout=None):
    """Run git non-interactively and return the completed process."""
    env = os.environ.copy()
    env["GIT_TERMINAL_PROMPT"] = "0"
    return subprocess.run(
        ["git", *args],
        cwd=cwd,
        env=env,
        input=stdin,
        check=True,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


def copy_from_checkout(rel_path, checkout_root, dest_root):
    """Copy one file list entry out of a sparse Git checkout."""
    rel = rel_path.rstrip("/")
    src = os.path.join(checkout_root, rel)
    dst = os.path.join(dest_root, rel)
    if rel_path.endswith("/"):
        shutil.copytree(src, dst, dirs_exist_ok=True)
    else:
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.copy2(src, dst)


def download_via_git(items, basedir, repo_url):
    """Download files and folders with one shallow, sparse Git clone.

    Only the requested paths are checked out and copied, so no .git
    directory ends up in the testdata tree. A single attempt is made on
    purpose: retrying against a rejecting server can get clients blocked.
    """
    if shutil.which("git") is None:
        logging.warning("git is not available, cannot use sparse checkout")
        return False

    missing = [item for item in items if not item_exists(item, basedir)]
    if not missing:
        logging.debug(
            "All requested items already exist in %s",
            os.path.abspath(basedir),
        )
        return True

    os.makedirs(basedir, exist_ok=True)
    tmpdir = tempfile.mkdtemp(
        prefix="arts-testdata-",
        dir=os.path.dirname(os.path.abspath(basedir)),
    )
    try:
        logging.info("Cloning %s (depth 1, sparse)...", repo_url)
        clone = run_git(
            [
                "clone",
                "--depth",
                "1",
                "--single-branch",
                "--filter=blob:none",
                "--sparse",
                repo_url,
                tmpdir,
            ],
            timeout=NETWORK_TIMEOUT,
        )

        # The client records remote.origin.partialclonefilter whether or not the
        # server honoured the filter, so the clone's own warning is the only
        # reliable sign that the filter was ignored.
        if "filtering not recognized" in clone.stderr:
            logging.warning(
                "Server ignored the blob filter, so this clone may be larger "
                "than expected"
            )

        # A leading slash anchors each pattern to the repository root.
        # Entries ending in "/" are directories, the others are files.
        patterns = "".join(f"/{item}\n" for item in missing)
        run_git(
            ["sparse-checkout", "set", "--no-cone", "--stdin"],
            cwd=tmpdir,
            stdin=patterns,
            timeout=NETWORK_TIMEOUT,
        )

        for item in missing:
            copy_from_checkout(item, tmpdir, basedir)
            logging.info(f"Downloaded {item}")
        return True
    except subprocess.TimeoutExpired:
        logging.error("git clone timed out after %s seconds", NETWORK_TIMEOUT)
        return False
    except (subprocess.CalledProcessError, OSError) as err:
        stderr = getattr(err, "stderr", None)
        if stderr:
            logging.error(f"git failed: {stderr.strip()}")
        else:
            logging.error(f"git failed: {err}")
        return False
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def download_via_svn(rel_path, basedir, baseurl):
    """Download a single file from SVN if it doesn't already exist."""
    f = os.path.join(basedir, rel_path)
    if os.path.exists(f):
        logging.debug(f"Skipping {rel_path}, exists at {os.path.abspath(f)}")
        return True

    os.makedirs(os.path.dirname(f), exist_ok=True)
    if download_file(f"{baseurl}{rel_path}", f):
        logging.info(f"Downloaded {rel_path} (SVN fallback)")
        return True

    return False


xml = "https://gitlab.rrz.uni-hamburg.de/atmtools/arts-xml-data"
cat = "https://gitlab.rrz.uni-hamburg.de/atmtools/arts-cat-data"
xml_fallback = "https://arts.mi.uni-hamburg.de/svn/rt/arts-xml-data/trunk/"
cat_fallback = "https://arts.mi.uni-hamburg.de/svn/rt/arts-cat-data/trunk/"

file_list_path = sys.argv[1]
filename = os.path.basename(file_list_path)

if filename.startswith("xml"):
    baseurl = xml
    baseurl_fallback = xml_fallback
    basedir = "arts-xml-data"
elif filename.startswith("cat"):
    baseurl = cat
    baseurl_fallback = cat_fallback
    basedir = "arts-cat-data"
else:
    raise RuntimeError(f"Unknown file list {file_list_path}")

if len(sys.argv) > 2:
    basedir = os.path.join(sys.argv[2], basedir)

with open(file_list_path, "r") as f:
    items = [
        line.strip() for line in f if line.strip() and not line.strip().startswith("#")
    ]

repo_url = baseurl + ".git"
if download_via_git(items, basedir, repo_url):
    logging.info("Test data is ready")
else:
    logging.warning(
        "Could not download via git sparse checkout, "
        "falling back to individual SVN downloads"
    )
    for item in items:
        logging.debug(f"Processing {item}...")

        if item.endswith("/"):
            files_to_download = list_directory_svn(baseurl_fallback, item)
            if files_to_download is None:
                raise RuntimeError(f"Failed to list directory {item}")
            for rel_path in files_to_download:
                if not download_via_svn(rel_path, basedir, baseurl_fallback):
                    raise RuntimeError(f"Failed to download file {rel_path}")
        else:
            if not download_via_svn(item, basedir, baseurl_fallback):
                raise RuntimeError(f"Failed to download file {item}")
