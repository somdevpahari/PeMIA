"""Allow ``python -m pemia`` to behave like the ``pemia`` command."""

from .cli import main


if __name__ == "__main__":
    raise SystemExit(main())
