"""Windows-only COM export in a separate process. No clipboard, templates or UI hooks."""

import importlib.util
import os
import subprocess
import sys
import time
from pathlib import Path


def _busy() -> bool:
    """Distinguish running applications from exited process records retained by Windows."""
    import threading

    import pythoncom
    import pywintypes
    import win32com.client

    def has_threads():
        service = win32com.client.GetObject("winmgmts:root/cimv2")
        processes = service.ExecQuery(
            "SELECT ThreadCount FROM Win32_Process WHERE Name LIKE 'ChemDraw%'"
        )
        return any(p.ThreadCount is None or int(p.ThreadCount) > 0 for p in processes)

    # pythoncom owns the main thread apartment. Pair manual setup only on other threads.
    initialized = False
    try:
        if threading.current_thread() is not threading.main_thread():
            try:
                pythoncom.CoInitializeEx(pythoncom.COINIT_APARTMENTTHREADED)
                initialized = True
            except pywintypes.com_error as exc:
                if exc.hresult != -2147417850:
                    raise
        return has_threads()
    except pywintypes.com_error as exc:
        raise OSError("Unable to query running applications") from exc
    finally:
        if initialized:
            pythoncom.CoUninitialize()


def availability() -> tuple[bool, str]:
    if os.name != "nt":
        return False, "The desktop bridge requires Windows. Portable rendering is available."
    if importlib.util.find_spec("win32com") is None:
        return False, "Install pywin32 in the MolQuill Python environment."
    import winreg

    for name in ("ChemDraw_x64.Application", "ChemDraw.Application"):
        try:
            with winreg.OpenKey(winreg.HKEY_CLASSES_ROOT, name + "\\CLSID"):
                pass
        except OSError:
            continue
        try:
            if _busy():
                return (
                    False,
                    "ChemDraw is already running. Leave this session untouched or close it yourself.",
                )
        except (OSError, subprocess.SubprocessError):
            return False, "Could not check whether ChemDraw is already in use."
        return True, name
    return False, "No registered ChemDraw COM server found."


def _worker(folder: Path, single: bool):
    import win32com.client

    ready, program = availability()
    if not ready:
        raise RuntimeError(program)
    app = win32com.client.DispatchEx(program)
    # Do not hide, close or reuse any pre-existing desktop document.
    if app.Documents.Count:
        raise RuntimeError("Unexpected active documents. Native conversion stopped.")
    doc = None
    try:
        app.Visible = False
        doc = app.Documents.Open(str(folder / "figure.cdxml"))
        doc.SaveAs(str(folder / "figure.cdx"), "chemical/x-cdx")
        doc.Close()
        doc = None
        doc = app.Documents.Open(str(folder / "figure.cdx"))
        doc.SaveAs(str(folder / "reopened.cdxml"), "chemical/x-cdxml")
        doc.SaveAs(str(folder / "export.svg"), "image/svg+xml")
        if single:
            doc.SaveAs(str(folder / "reopened.mol"), "chemical/x-mdl-molfile")
        doc.Close()
        doc = None
    finally:
        try:
            if doc is not None:
                doc.Close()
        finally:
            if app.Documents.Count == 0:
                app.Quit()


def _wait_after_export(timeout):
    """Wait only after our worker succeeds. Never attach to an existing session.

    Windows sometimes retains a single exit thread for over 25 seconds.
    A second sheet must recheck availability before opening any document.
    """
    deadline = time.monotonic() + min(75, max(0, timeout))
    interval = 0.4
    while time.monotonic() < deadline and _busy():
        time.sleep(min(interval, max(0, deadline - time.monotonic())))
        interval = min(1.2, interval * 1.3)


def export(folder: Path, single: bool, timeout=90):
    if os.name != "nt":
        raise RuntimeError("Native output requires Windows ChemDraw")
    try:
        result = subprocess.run(
            [
                sys.executable,
                str(Path(__file__).resolve()),
                str(folder.resolve()),
                "one" if single else "many",
            ],
            timeout=timeout,
            # The MCP transport may already be blocking on its input pipe.
            # A worker never needs that stream and must not inherit it.
            stdin=subprocess.DEVNULL,
            capture_output=True,
            creationflags=subprocess.CREATE_NO_WINDOW,
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(
            "ChemDraw timed out. Inspect any license or modal prompt. "
            "No desktop process was force-closed."
        ) from exc
    if result.returncode:
        detail = result.stderr.decode("utf-8", "replace").strip().splitlines()
        error = detail[-1][:350] if detail else "No diagnostic message"
        raise RuntimeError(f"ChemDraw conversion failed: {error}")
    # COM can return before the desktop process releases its automation registration.
    # Never kill the process, even if another user session starts during this wait.
    _wait_after_export(timeout)
    names = ["figure.cdx", "reopened.cdxml", "export.svg"]
    if single:
        names.append("reopened.mol")
    if not all((folder / n).is_file() and (folder / n).stat().st_size > 0 for n in names):
        raise RuntimeError("ChemDraw returned incomplete files")


if __name__ == "__main__":
    import win32event

    gate = win32event.CreateMutex(None, False, "Local\\MolQuillDesktopDrawing")
    if win32event.WaitForSingleObject(gate, 0) == win32event.WAIT_TIMEOUT:
        raise RuntimeError("Another MolQuill conversion is in progress")
    try:
        _worker(Path(sys.argv[1]), sys.argv[2] == "one")
    finally:
        win32event.ReleaseMutex(gate)
        gate.Close()
