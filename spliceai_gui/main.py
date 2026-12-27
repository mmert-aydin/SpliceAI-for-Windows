import sys
import threading

from PySide6.QtGui import QIcon
from PySide6.QtWidgets import QApplication, QDialog

from . import i18n, theme
from .assets_paths import LOGO_PNG
from .first_launch_dialog import FirstLaunchDialog
from .spliceai_setup import activate_packages_dir, is_spliceai_installed


def configure_app_icon(app):
    """Sets the app-wide default window icon (inherited by any window/dialog
    that doesn't set its own). Split out from main() so it's callable/testable
    without invoking main()'s blocking app.exec()."""
    if LOGO_PNG.exists():
        app.setWindowIcon(QIcon(str(LOGO_PNG)))


def show_first_launch_notice(app, load=None):
    """Shows the mandatory startup notice and waits for it to be dismissed.

    Runs before the main window exists, so this is the one point where the
    about-to-close dialog could be Qt's "last window" -- quitOnLastWindowClose
    defaults to True, which would otherwise risk quitting the whole app the
    moment this dialog closes, before MainWindow ever gets a chance to open.
    Disabled for the duration of this call and restored right after, so the
    dialog closing can never be mistaken for the app's last window closing.

    Returns True if the user clicked "I have read and accept the terms",
    False if they clicked "Decline" -- callers must not build MainWindow at
    all when this returns False.
    """
    previous = app.quitOnLastWindowClosed()
    app.setQuitOnLastWindowClosed(False)
    try:
        dialog = FirstLaunchDialog()
        dialog.load = load          # given: "accept" shows a loading bar and runs it, then the dialog closes
        result = dialog.exec()
    finally:
        app.setQuitOnLastWindowClosed(previous)
    return result == QDialog.Accepted


def show_spliceai_setup_notice_if_needed(app):
    """Shows the SpliceAI setup dialog if the package isn't importable --
    same quitOnLastWindowClosed guard as show_first_launch_notice, and for
    the same reason (no MainWindow exists yet at this point).

    Unlike the first-launch notice, this is never a hard gate: SpliceAI is
    only required for live scoring, so both "Done" (installed successfully)
    and "Continue without SpliceAI" (declined/skipped) let startup proceed --
    callers don't need to check this call's return value to decide whether to
    build MainWindow. It exists purely to make the "what's missing and what
    do I do about it" message visible up front instead of only surfacing the
    first time a live-scoring run fails.
    """
    if is_spliceai_installed():
        return
    from .spliceai_setup_dialog import SpliceAISetupDialog    # after the notice: in the language chosen there

    previous = app.quitOnLastWindowClosed()
    app.setQuitOnLastWindowClosed(False)
    try:
        SpliceAISetupDialog().exec()
    finally:
        app.setQuitOnLastWindowClosed(previous)


def build_and_show_main_window():
    # Imported only now, after the first-launch notice: its texts are built at import, in the language the
    # notice may just have switched to (i18n.py).
    from .main_window import MainWindow

    window = MainWindow()
    window.show()
    return window


def load_with_bar(app, holder):
    """The loader for the first notice's bar: the main window's module (the long part, several seconds on an old
    PC) imports in a thread while the bar creeps on and the window stays alive; then the window is built (the bar
    waits at 80) and shown, and the notice closes."""
    import importlib
    import time

    def load(progress):
        def work():
            try:
                importlib.import_module("spliceai_gui.main_window")
            except Exception:
                pass                # the real import below reports it
        thread = threading.Thread(target=work, daemon=True)
        thread.start()
        started = time.monotonic()
        while thread.is_alive():
            progress(int(75 * (1 - 0.5 ** ((time.monotonic() - started) / 3))))     # towards 75, half-way every 3 s
            app.processEvents()
            thread.join(0.03)
        progress(80)
        app.processEvents()
        holder["window"] = build_and_show_main_window()
        progress(100)
        app.processEvents()
    return load


def _preload():
    """Background thread: loads the slow libraries (several seconds on an old PC) and warms the Java check
    while the person is still reading the first notice, so the main window doesn't wait for them after
    "accept". No text of the app is built here, so the language chosen in the notice isn't affected."""
    try:
        import numpy, pandas, pyfaidx, truststore    # noqa: F401
        from spliceai_pipeline import haplotype, mane, net, snpeff    # noqa: F401
        snpeff.find_java()
    except Exception:
        pass    # only a head start: the real code path reports any problem itself


def main():
    # SpliceAI installed by this app lives in a per-user folder outside the
    # app (see spliceai_setup.PACKAGES_DIR); make it importable before anything
    # checks for it.
    activate_packages_dir()
    app = QApplication(sys.argv)
    theme.apply_theme(app)
    i18n.install_qt_translation(app)
    configure_app_icon(app)
    threading.Thread(target=_preload, daemon=True).start()
    holder = {}
    # The bar only when no setup dialog has to come between the notice and the window.
    accepted = show_first_launch_notice(app, load_with_bar(app, holder) if is_spliceai_installed() else None)
    if not accepted:
        return 0
    show_spliceai_setup_notice_if_needed(app)
    window = holder.get("window") or build_and_show_main_window()
    # Non-blocking: points a fresh install at the reference data it still
    # needs. Skipped when the window found the files by itself.
    from .reference_note import show_reference_note_if_needed

    show_reference_note_if_needed(window, window.reference_paths())
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
