"""Fiber Browser: a local web viewer for Fiber-seq single molecules (m6A + footprints)."""
import os

__version__ = "0.1.0"

# indexes, liftovers, sessions, recent files and the sharing key live here, never next to the data
CACHE_DIR = os.path.abspath(os.path.expanduser(os.environ.get("FIBERBROWSER_HOME", "~/.fiberbrowser")))
