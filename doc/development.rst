Development and contributing
============================

Thank you for your interest in contributing to CNVkit! This page is the
detailed developer guide: environment setup, code style, testing, the pull
request process, and the maintainer workflows for building documentation and
Docker images.

CNVkit is scientific software used in medical research, so we value:

- Correctness over cleverness
- Clear code over compact code
- Thorough testing for critical functionality

For day-to-day architecture and coding conventions, see ``CLAUDE.md`` in the
repository root.


Development setup
-----------------

The supported development environment is a `pixi <https://pixi.sh>`_
workspace. Its manifest is the set of ``[tool.pixi.*]`` tables in
``pyproject.toml``, and the committed lockfile ``pixi.lock`` records the exact
build of every package for Linux (x86-64 and ARM) and for macOS on Apple
silicon. Installations from the same lockfile on the same platform contain the
same package builds, so when a test starts to fail, a change in the code or in
``pixi.lock`` is the first place to look, rather than a dependency that changed
without a record.

Install pixi and Git, then, in the repository::

    pixi install
    pixi run pre-commit install

``pixi install`` creates the environment under ``.pixi/``. It contains
Python 3.12; R with the Bioconductor package DNAcopy, which the default CBS
segmentation method calls; CNVkit itself in editable mode, with its test
dependencies (pytest, mypy and ruff among them); and the tox, pre-commit, build
and twine tools. Run a single command in the environment with ``pixi run``, as
in ``pixi run pytest test/``, or start a shell inside it with ``pixi shell``.
The commands on the rest of this page assume such a shell.

Conda supplies only the Python interpreter and R with DNAcopy, from conda-forge
and Bioconda; every Python package comes from PyPI. The version floors
therefore remain in one place, ``requirements/*.txt``, which the package
metadata, tox and Read the Docs also read.

VS Code DevContainer
~~~~~~~~~~~~~~~~~~~~

Open the project in VS Code and choose "Reopen in Container". The container
runs ``pixi install --locked``, so it builds its environment from the same
lockfile. Its ``.pixi/`` directory is a separate Docker volume rather than
part of the source checkout, because an environment built for the host's
operating system cannot be shared with the container's Linux environment. In
the container's terminal, run ``pixi shell`` first, or prefix commands with
``pixi run``.

Without pixi
~~~~~~~~~~~~

An editable install into any Python 3.11 or later environment also works,
although its dependency versions are not pinned. R and DNAcopy must then be
installed separately, as described in the README::

    pip install -e '.[test]' pre-commit
    pre-commit install

Other Python versions
~~~~~~~~~~~~~~~~~~~~~

The pixi environment provides a single interpreter. The environments defined in
``tox.ini`` cover Python 3.11 through 3.14, and ``py311-min`` runs the test
suite with every dependency at its minimum supported version
(``requirements/min.txt``); continuous integration runs a subset of them. tox
is installed in the pixi environment, which provides no interpreter other than
Python 3.12. For any other version, tox looks for an interpreter on the
``PATH``; if it finds none, it reports that environment as skipped, and it
exits with an error when every requested environment was skipped. With
Python 3.11 installed::

    tox -e py311-min

Updating the lockfile
~~~~~~~~~~~~~~~~~~~~~

The lockfile changes when the manifest changes or when a re-solve is requested:

- pixi detects an edit to the ``[tool.pixi.*]`` tables on its own. The next
  ``pixi install`` or ``pixi run`` re-solves, and ``pixi install --locked``
  refuses to proceed until it has.
- ``pixi update`` re-solves every package to the newest version the manifest
  and the floors permit, and ``pixi update <package>`` updates only the named
  packages.
- pixi 0.84.1 does not reliably detect an edit to
  ``requirements/*.txt``. ``pixi lock`` reports the lockfile as up to date,
  and ``pixi update cnvkit`` misses a newly added dependency until the
  modification time of ``pyproject.toml`` changes. After changing a floor or
  adding a dependency there, run ``touch pyproject.toml && pixi update cnvkit``.

Commit the new ``pixi.lock`` in the same pull request as the change that
required it. Git treats ``pixi.lock`` as a binary file when merging, so when
two branches both change it, the merge stops with a conflict and no conflict
markers; take either side's file (``git checkout --ours pixi.lock`` or
``git checkout --theirs pixi.lock``), repeat the re-solve, and stage the result.


Pre-commit hooks
----------------

The project uses `pre-commit <https://pre-commit.com/>`_ to run code-quality
checks automatically before each commit. The configuration lives in
``.pre-commit-config.yaml``, and the tools it runs are configured in
``pyproject.toml`` (the ``[tool.ruff]`` and ``[tool.bandit]`` sections).

What gets checked
~~~~~~~~~~~~~~~~~

On every ``git commit``, and again on ``git push``:

1. **Ruff linting** -- style (PEP 8), common bugs, unused imports/variables,
   and modern Python idioms (pyupgrade)
2. **Ruff formatting** -- Black-compatible auto-formatting
3. **Bandit** -- scans for common security issues
4. **File hygiene** -- trailing whitespace, end-of-file newline, YAML/TOML
   syntax, merge-conflict markers, and large files (>5 MB)

When a hook fails, the commit is blocked. Formatting and whitespace issues are
auto-fixed in place -- review the changes with ``git diff``, ``git add`` them,
and commit again.

Running hooks manually
~~~~~~~~~~~~~~~~~~~~~~~

::

    pre-commit run                 # On staged files
    pre-commit run --all-files     # On the whole tree
    pre-commit run ruff --all-files  # A single hook
    pre-commit autoupdate          # Update hooks to their latest versions

The root ``Makefile`` also wraps the underlying tools::

    make pre-commit    # Install hooks and run on all files
    make lint          # Run ruff
    make format        # Auto-format code
    make security      # Run pip-audit + bandit

Skipping hooks (sparingly)
~~~~~~~~~~~~~~~~~~~~~~~~~~~

::

    git commit --no-verify    # Skip all hooks (not recommended)
    SKIP=bandit git commit    # Skip a specific hook

If a hook environment misbehaves, clear the pre-commit cache::

    pre-commit clean
    pre-commit gc


Code style and conventions
--------------------------

CNVkit uses **Ruff** for both linting and formatting:

- **Format:** Black-compatible, 88-character line length
- **Style:** PEP 8 with project-specific exceptions (see ``pyproject.toml``)
- **Type hints:** encouraged; checked with mypy (``mypy`` checks ``cnvlib`` and
  ``skgenome``)
- **Docstrings:** use for public APIs, in RST format for Sphinx

Key conventions:

- Code must work with Python 3.11+
- Use pytest, not unittest
- Subprocess calls are allowed for bioinformatics tools (samtools, R, etc.)
- Use descriptive variable names (e.g. ``bam_fname`` for file paths)
- Each command has a ``_cmd_*()`` function for CLI parsing, and most have a ``do_*()``
  function for the core logic / Python API

See ``CLAUDE.md`` for the full architecture notes and modern-Python style rules.


Testing
-------

Run the test suite directly with pytest::

    pytest test/                   # All tests
    pytest test/test_cnvlib.py     # A specific file
    pytest -v -k "batch"           # Tests matching a pattern

Or use the Makefile and tox for broader coverage::

    make test          # pytest -n auto
    make test-all      # tox: full matrix across Python versions
    cd test && make mini   # Integration tests with real genomic data

When writing tests:

- Add unit tests for new functionality under ``test/``
- Write a failing test first, then implement the fix or feature
- Use descriptive names, e.g. ``test_batch_with_bedgraph_input()``
- Cover edge cases: empty inputs, NaN/missing values, single-element arrays
- Integration tests go in ``test/Makefile``

Check coverage locally::

    pytest --cov=cnvlib --cov=skgenome test/
    tox -e coverage


Documentation
-------------

User-facing documentation lives in this ``doc/`` directory and is built with
Sphinx, then published to `ReadTheDocs <https://cnvkit.readthedocs.io>`_::

    make docs          # Build the HTML docs (via tox -e doc)
    make docs-serve    # Build and serve locally at http://localhost:8000

When you add or change a user-facing feature, update the relevant ``doc/*.rst``
page in the same pull request.

The :doc:`cli-reference` page lists the changes to each command by version. They
are recorded in ``doc/_ext/cli_history.json``, and ``tox -e doc`` and the test
suite fail if an option was added, changed or removed without an entry. To add
the entries under the version in development, run::

    python doc/_ext/cli_history.py --update

An added option needs nothing else. For a changed or removed option, replace the
empty note (``""``) with a sentence for users, or with ``false`` if the change
makes no difference to them. If the same command line gives different results,
add a sentence by hand to the ``behavior`` part of that version, under the names
of the commands it concerns.

On the other pages, describe only the current behavior in the text. If readers need to
know that it changed, add a ``versionchanged`` directive of one or two sentences after
the passage.

To rename a command and keep the old name as an alias, first rename its options in
the ``arguments`` and ``notes`` of the earlier versions (``"old --option"`` becomes
``"new --option"``, but the entry ``"old"`` stays). Otherwise, they are recorded as
added. Then run ``--update`` and add a note that names the old command, as the one
for ``genemetrics`` does.


Pull request process
--------------------

1. Create a feature branch (``git checkout -b feature/your-feature-name``).
2. Make your changes following the conventions above.
3. Ensure the tests pass and the code is formatted.
4. Update documentation for any user-facing change.
5. Push your branch and open a pull request on GitHub with a clear description.

Before opening a PR, confirm:

- Tests pass locally (``pytest test/``)
- Code is formatted (``make format``)
- Pre-commit hooks pass
- Documentation is updated (if needed)
- The pull request description states any change to numerical output or file formats,
  since the release notes are written from it


Building distributions
----------------------

Build a wheel and source distribution into ``dist/``::

    make build


Releasing to PyPI
-----------------

The full, narrative release procedure lives in the `Release procedure
<https://github.com/etal/cnvkit/wiki/Release-procedure>`_ wiki page. The
repository enforces one invariant mechanically: **the ``master`` branch always
carries a development version** (``X.Y.Z.devN``), and a plain ``X.Y.Z`` version
exists only transiently on the tagged release commit. The ``Version Guard``
GitHub Actions workflow fails any master build or pull request whose
``cnvlib/_version.py`` is left on a plain release version, which prevents the
post-release ``.dev0`` bump from being silently skipped. On a pushed ``vX.Y.Z``
tag, the workflow also requires ``cnvlib/_version.py`` to equal the tag's
version. Check the development-version rule locally with::

    make check-version

To cut a release, once the notes are written:

1. Set ``cnvlib/_version.py`` to the plain release version ``X.Y.Z`` (drop the
   ``.devN`` suffix) and commit.
2. Tag the commit with the summarized changelog as its message, but do not push
   the tag yet::

       git tag vX.Y.Z -aF release-notes.md

3. Build the Python distributions and upload them to PyPI::

       make release_version=X.Y.Z upload-pypi

   The ``upload-pypi`` target runs ``make build`` first, which empties
   ``dist/`` and rebuilds it.
4. Confirm that pip can resolve the new version, as the Docker build will after
   the tag is pushed::

       pip download --no-deps --no-cache-dir -d "$(mktemp -d)" cnvkit==X.Y.Z

   PyPI serves its package index from a cache, so this can fail for some
   minutes after a successful upload. Repeat the check rather than the upload.
   The version-specific endpoint ``https://pypi.org/pypi/cnvkit/X.Y.Z/json``
   can show whether the upload itself succeeded while pip still cannot resolve
   the version.
5. Push the tag::

       git push origin vX.Y.Z

   The tag starts the ``Docker Build and Push`` workflow, which installs
   ``cnvkit==X.Y.Z`` from PyPI into the image, so the upload must precede the
   tag push.
6. Bump ``cnvlib/_version.py`` to the next development version
   ``X.Y.(Z+1).dev0``, commit, and push ``master``, which also publishes the
   release commit from step 1. (``Version Guard`` enforces that this step is not
   forgotten.)
7. Create the GitHub release from the tag::

       gh release create vX.Y.Z --title "" --notes-file release-notes.md \
           --latest --verify-tag

   The title is left empty because the release notes begin with a
   ``# Version X.Y.Z`` heading, and a title would duplicate it. For a release
   that is not the highest version overall, pass ``--latest=false`` instead of
   ``--latest``, so that GitHub continues to mark the highest release as latest.


Building and releasing Docker images
------------------------------------

End-user instructions for *running* the published images are in
:doc:`docker`. The workflows below are for maintainers.

The image does not use the pixi environment. Its ``Dockerfile`` installs the
conda packages listed in ``conda-env.yml``, which are the runtime dependencies
only, into the image's base environment, and then installs CNVkit with pip.
A change to the image's dependencies is therefore an edit to
``conda-env.yml``.

Build and smoke-test images locally
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

::

    make docker        # Build the production image (etal/cnvkit:devel) from source
    make docker-test   # Run cnvkit.py version inside the image

Build and push a release
~~~~~~~~~~~~~~~~~~~~~~~~~~

::

    make release_version=0.9.14 docker-release   # Build a tagged image from PyPI
    make release_version=0.9.14 docker-push      # Push to Docker Hub (needs auth)

These targets tag and push only the exact version; the floating tags
``latest`` and ``X.Y`` are published by the automated build below.

Automated builds (GitHub Actions)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Docker images are built and pushed automatically:

- On every commit to ``master``: ``etal/cnvkit:devel``
- On every version tag: the exact version, that is, the tag without its
  leading ``v`` (``v0.9.14`` publishes ``etal/cnvkit:0.9.14``). The highest
  stable release in its minor series also publishes ``etal/cnvkit:X.Y``, and
  the highest stable release overall also publishes ``etal/cnvkit:latest``.

A stable release tag consists of three or more numeric components
(``v0.9.14``, ``v0.9.14.1``), and releases are ranked by version, not by
date, so the floating tags never move backward. A prerelease tag, or a tag
that is not the highest in its series, publishes only its exact version.

A release build starts when the version tag is pushed, following the steps in
`Releasing to PyPI`_. The build installs the release from PyPI, so the upload
must precede the tag push. GitHub Actions runs the workflow file as it exists
in the tagged commit, so a maintenance branch cut from an older release must
carry the current ``.github/workflows/docker-build.yml`` before its tag is
pushed. The ``v0.9.14`` tag carries an older version of this file that moves
``latest`` on every tag, so re-running its workflow uses that old rule, and
earlier release tags carry no such file at all.

Docker Hub credentials
~~~~~~~~~~~~~~~~~~~~~~~

For maintainers who push images or set up CI:

1. Create a Docker Hub access token at
   https://hub.docker.com/settings/security
2. Add these secrets to the GitHub repository settings:

   - ``DOCKER_USERNAME`` -- your Docker Hub username
   - ``DOCKER_PASSWORD`` -- your Docker Hub access token

GitHub Container Registry (optional)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Docker Hub is the primary registry, but images can also be pushed to
``ghcr.io`` as a backup. To enable it, uncomment the GHCR sections in
``.github/workflows/docker-build.yml`` and set ``DOCKER_IMAGE`` to
``ghcr.io/${{ github.repository_owner }}/cnvkit``.


Getting help
------------

- Questions about contributing: open a
  `GitHub Discussion <https://github.com/etal/cnvkit/discussions>`_
- Questions about CNVkit usage: ask on
  `Biostars <https://www.biostars.org/t/CNVkit/>`_
- Bug reports: `GitHub Issues <https://github.com/etal/cnvkit/issues>`_


Code of conduct
---------------

Be respectful and constructive, focus on what is best for the community, and
show empathy toward other contributors.


License
-------

By contributing to CNVkit, you agree that your contributions will be licensed
under the Apache License 2.0.
