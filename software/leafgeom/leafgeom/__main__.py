"""python -m leafgeom  opens the point-and-click front end in your browser."""
import os
import sys


def main():
    try:
        from streamlit.web import cli as stcli
    except ImportError:
        sys.exit("The front end needs Streamlit:  pip install streamlit  (or  pip install .[gui])")
    app = os.path.join(os.path.dirname(os.path.abspath(__file__)), "app.py")
    sys.argv = ["streamlit", "run", app]
    sys.exit(stcli.main())


if __name__ == "__main__":
    main()
