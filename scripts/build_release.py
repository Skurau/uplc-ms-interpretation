"""Publisher operation: freeze a new copy of the skill for subsequent qualification."""
import argparse
from runtime import ROOT, VERSION, bootstrap, dump, environment_profile, font_profile, members, waters_profile

bootstrap()
from canonical import digest
from conda_lock import write_explicit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replace-development-lock", action="store_true")
    args = parser.parse_args()
    dest = ROOT / "release.json"
    if dest.exists() and not args.replace_development_lock:
        parser.error("a release already exists; use a separate build or explicitly replace the development lock")
    write_explicit(ROOT / "assets/windows-conda-explicit.txt")
    release = {"release_id": VERSION, "format": "independent-v1", "qualification": "not_tested",
               "members": members(), "compute_profile": environment_profile(),
               "fonts": font_profile(), "waters_reader": waters_profile(),
               "protocols": ["dual-polarity-candidates-v4", "same-injection-dual-method-v1"],
               "methods": [], "supported_input": ["waters-registered-dac", "trace-csv-v1"]}
    if not all(release["fonts"].values()):
        raise ValueError("publisher font set incomplete")
    release["release_sha256"] = digest("release", release)
    dump(dest, release)
    print(release["release_sha256"])


if __name__ == "__main__":
    main()

