import pathlib
import sys
import msilib
import msilib.schema
import msilib.sequence
from msilib import CAB, Directory, Feature, add_data

ROOT = pathlib.Path(__file__).resolve().parent.parent
DIST = ROOT / "dist"
EXE_PATH = DIST / "Graphium.exe"
ICON_PATH = ROOT / "assets" / "graphium.ico"
README_PATH = ROOT / "README.md"
LICENSE_PATH = ROOT / "LICENSE"
MSI_PATH = DIST / "Graphium-1.2.0-x64.msi"

VERSION = "1.2.0"
UPGRADE_CODE = "{B7A6F4C0-8E2B-4E91-9A2D-7F3E912C4B10}"


def build_msi() -> int:
    for required in (EXE_PATH, ICON_PATH, README_PATH, LICENSE_PATH):
        if not required.exists():
            print(f"Missing required file: {required}", file=sys.stderr)
            return 1

    for old_msi in DIST.glob("Graphium-*-x64.msi"):
        old_msi.unlink()

    db = msilib.init_database(
        str(MSI_PATH),
        msilib.schema,
        ProductName="Graphium",
        ProductCode=msilib.gen_uuid(),
        ProductVersion=VERSION,
        Manufacturer="Graphium",
    )

    si = db.GetSummaryInformation(20)
    si.SetProperty(msilib.PID_TITLE, "Graphium Installer")
    si.SetProperty(msilib.PID_SUBJECT, "Graphium — Análise bioestatística e gráficos científicos")
    si.SetProperty(msilib.PID_AUTHOR, "Graphium")
    si.SetProperty(msilib.PID_TEMPLATE, "x64;1033")
    si.SetProperty(msilib.PID_PAGECOUNT, 200)
    si.Persist()

    msilib.add_tables(db, msilib.sequence)

    add_data(
        db,
        "Property",
        [
            ("UpgradeCode", UPGRADE_CODE),
            ("ARPPRODUCTICON", "GraphiumIcon"),
            ("ARPURLINFOABOUT", "https://github.com/gllhRm/Graphium"),
            ("ALLUSERS", "1"),
            ("INSTALLLEVEL", "1"),
        ],
    )

    add_data(db, "Icon", [("GraphiumIcon", msilib.Binary(str(ICON_PATH)))])

    cab = CAB("GraphiumCab")
    root_dir = Directory(db, cab, None, str(ROOT), "TARGETDIR", "SourceDir")
    pf_dir = Directory(db, cab, root_dir, ".", "ProgramFiles64Folder", ".")
    app_dir = Directory(db, cab, pf_dir, ".", "INSTALLDIR", "Graphium", componentflags=256)
    pm_dir = Directory(db, cab, root_dir, ".", "ProgramMenuFolder", ".")
    Directory(db, cab, pm_dir, ".", "ProgramMenuDir", "Graphium", componentflags=256)
    Directory(db, cab, root_dir, ".", "DesktopFolder", ".")

    feature = Feature(
        db,
        "MainFeature",
        "Graphium",
        "Aplicativo Graphium para bioestatística e visualização científica.",
        1,
        directory="INSTALLDIR",
    )
    feature.set_current()

    app_dir.start_component("GraphiumExeComp", keyfile="Graphium.exe", flags=256)
    exe_id = app_dir.add_file(str(EXE_PATH))

    app_dir.start_component("GraphiumDocsComp", flags=256)
    app_dir.add_file(str(README_PATH))
    app_dir.add_file(str(LICENSE_PATH))

    add_data(
        db,
        "ProgId",
        [("Graphium.Project", None, None, "Projeto Graphium", "GraphiumIcon", 0)],
    )
    add_data(
        db,
        "Extension",
        [("graphium", "GraphiumExeComp", "Graphium.Project", "application/x-graphium", "MainFeature")],
    )
    add_data(
        db,
        "Verb",
        [("graphium", "open", 0, "&Abrir no Graphium", '"%1"')],
    )

    add_data(
        db,
        "Shortcut",
        [
            (
                "StartMenuShortcut",
                "ProgramMenuDir",
                "Graphium",
                "GraphiumExeComp",
                f"[#{exe_id}]",
                None,
                "Análise bioestatística e gráficos científicos",
                None,
                "GraphiumIcon",
                0,
                None,
                "INSTALLDIR",
            ),
            (
                "DesktopShortcut",
                "DesktopFolder",
                "Graphium",
                "GraphiumExeComp",
                f"[#{exe_id}]",
                None,
                "Análise bioestatística e gráficos científicos",
                None,
                "GraphiumIcon",
                0,
                None,
                "INSTALLDIR",
            ),
        ],
    )

    add_data(
        db,
        "RemoveFile",
        [("RemovePmDir", "GraphiumExeComp", None, "ProgramMenuDir", 2)],
    )

    cab.commit(db)
    db.Commit()
    print(f"Built MSI: {MSI_PATH} ({MSI_PATH.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(build_msi())
