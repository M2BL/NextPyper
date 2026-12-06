from pathlib import Path
import sys

sys.path.append(str((Path(__file__).parent / "src").resolve()))

from cli import cli


def main():
    cli()


if __name__ == "__main__":
    main()
