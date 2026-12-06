"""Run the reproducible scientific experiment."""
import argparse

from braq import experiment


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=("simulate", "validate", "analyze", "all"))
    task = parser.parse_args().task
    if task in ("simulate", "all"):
        experiment.simulate()
    if task in ("validate", "all"):
        experiment.validate()
    if task in ("analyze", "all"):
        from braq.analyze import analyze

        analyze()


if __name__ == "__main__":
    main()
