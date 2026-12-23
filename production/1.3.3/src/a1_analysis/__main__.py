"""Allow ``python -m a1_analysis`` to behave like the ``a1`` command."""

from .cli import main


if __name__ == "__main__":
    raise SystemExit(main())
