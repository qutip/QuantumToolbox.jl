# [Contributor's Guide for Quantum Toolbox in Julia](@id doc-Contribute)
[![Zulip](https://img.shields.io/badge/Zulip%20Chat-join-6f73af.svg)](https://quantumtoolbox-jl.zulipchat.com/#narrow/stream/General)

## [Quick Start](@id doc-Contribute:Quick-Start)

### [Git Tutorial](@id doc-Contribute:Git-Tutorial)

`QuantumToolbox.jl` is developed using the [`git`](https://git-scm.com/) version-control system, with the [main repository](https://github.com/qutip/QuantumToolbox.jl) hosted in the [qutip organisation on GitHub](https://github.com/qutip). You will need to be familiar with [`git`](https://git-scm.com/) as a tool, and the [GitHub Flow](https://docs.github.com/en/get-started/quickstart/github-flow) workflow for branching and making pull requests. The exact details of environment set-up, build process, and runtests vary by repository are discussed below. In overview, the steps to contribute are:

- Consider creating an issue on the GitHub page of the relevant repository, describing the change you think should be made and why, so we can discuss details with you and make sure it is appropriate.
- *__If this is your first contribution__*, make a fork of the relevant repository on GitHub (which will be called as `origin`) and clone it to your local computer. Also add our copy as a remote (let's call it `qutip` here): `git remote add qutip https://github.com/qutip/<repo-name>`.
- Start from the `main` branch in your local computer (`git checkout main`), and pull all the changes from the remote (`qutip`) repository (on GitHub) to make sure you have an up-to-date copy: `git pull qutip main`.
- Switch to a new `git` branch in your local computer: `git checkout -b <branch-name>`.
- Make the changes you want.
- Go through the following build processes (if the changes you made relates to any of them) locally in your computer to build the final result so you can check your changes work sensibly:
    - Write and make sure all the runtests pass. See [here](@ref doc-Contribute:Runtests) for more details.
    - Make sure all the changes match the `Julia` code format (style). See [here](@ref doc-Contribute:Julia-Code-Format) for more details.
    - Improve and make sure the documentation can be built successfully. See [here](@ref doc-Contribute:Documentation) for more details.
    - Describe the changes in the `Release notes` section of the pull request. See [here](@ref doc-Contribute:Release-Notes) for more details.
- Add the changed files to the `git` staging area `git add <file1> <file2> ...`, and then create some commits with short-but-descriptive names: `git commit`.
- Push the changes to your fork (`origin`): `git push -u origin <branch-name>`. You won’t be able to push to the remote (`qutip`) repositories directly.
- Go to the GitHub website for the repository you are contributing to, click on the “Pull Requests” tab, click the “New Pull Request” button, and follow the instructions there.

Once the pull request (PR) is created, some members of the QuTiP admin team will review the code to make sure it is suitable for inclusion in the library, to check the programming, and to ensure everything meets our standards. For some repositories, several automated CI pipelines will run whenever you create or modify a PR. In general, these will basically be the same ones which you can run locally, and all CI pipelines are required to pass online before your changes are merged to the remote `main` branch. There might be some feedbacks and requested changes. You can add more commits to address these, and push them to the branch (`<branch-name>`) of your fork (`origin`) to update the PR.

### [Make Command](@id doc-Contribute:Make-Command)

!!! note "Install `make` in Windows"
    The `make` command is not available by default on Windows. You will need to install a compatible version of `make` (for example via Git-for-Windows, MSYS2, or similar tools). A helpful reference for setting this up can be found here: https://stackoverflow.com/questions/66525016/how-to-run-make-command-in-gitbash-in-windows

To simplify common developer tasks, `QuantumToolbox.jl` provides a set of predefined `make` commands. These commands are defined in the repository’s file called `Makefile` and offer a convenient interface for running documentation builds, tests, formatting, and other maintenance routines.

If you are contributing for the first time, or have installed a fresh `julia` version, you should begin with:

```shell
make setup
```

to install necessary dependencies. Here are several other common commands:

```shell
make testgroups # show the available test groups
make test       # run the tests
make format     # format codes with Runic
make docs       # instantiate and build the documentation
make help       # view all commands
```

Each command may accept additional options or environment variables to customize its behavior. The following sections describe these commands in detail and explain the available configuration options.

## [Programming Standards](@id doc-Contribute:Programming-Standards)

The rest of this document covers programming standards for `QuantumToolbox.jl`.

### [Runtests](@id doc-Contribute:Runtests)

To run the test, use the following command under the *__root directory of the repository__* you are working on:

```shell
make test
```

This command will automatically rebuild `Julia` and run the script located in `test/runtests.jl` (should cover both the original tests and the new test(s) you add).

The tests are divided into several test groups, where the available groups can be shown with:

```shell
make testgroups
```

One can also run the test scripts just for a certain test group by adding an argument `GROUP=<test-group-name>` to the `make test` command. For example, to run the tests for group `Main`, one can use the following command:

```shell
make test GROUP=Main
```

#### [ParallelTestRunner.jl](@id doc-Contribute:ParallelTestRunner)

Almost all test `GROUP`s are run using [`ParallelTestRunner.jl`](https://github.com/JuliaTesting/ParallelTestRunner.jl), which automatically discovers every `.jl` file under the corresponding `**/test/**` folders and runs each one as an isolated `@testset` in a parallel worker process. This keeps individual test files independent from one another and speeds up each test group considerably.

Since each file runs in its own worker, you can filter down to a specific file (or set of files) instead of running the whole group. This works the same way for any of these `GROUP`s. First, find the available test names by passing `ARGS="--list"` as an extra argument of `make test`:

```shell
make test GROUP=Main ARGS="--list"
```

Then run one (or more) of the listed names by passing it the same way, matched with `startswith`. For example, to run only the tests in `test/main-test/basic_solvers/sesolve.jl`:

```shell
make test GROUP=Main ARGS="Main/basic_solvers/sesolve"
```

or every file under `test/main-test/basic_solvers/`:

```shell
make test GROUP=Main ARGS="Main/basic_solvers"
```

Other useful flags can be passed the same way, e.g. `ARGS="--verbose"` for more detailed output, or `ARGS="--jobs=N"` to control the number of parallel worker processes. See the [`ParallelTestRunner.jl` documentation](https://juliatesting.github.io/ParallelTestRunner.jl/) for more details.

### [Julia Code Format](@id doc-Contribute:Julia-Code-Format)

We use [`Runic.jl`](https://github.com/fredrikekre/Runic.jl) to format all the source codes.

To format the changed codes, use the following command under the *__root directory of the repository__* you are working on:

!!! note "Requirements"
    If this is your first time running `make` command in the local repository you are working on or you just had reinstalled `Julia`, you should run `make setup` first.

```shell
make format
```

### [Documentation](@id doc-Contribute:Documentation)

All the documentation source files [in markdown (`.md`) format] and build scripts should be located in the folder `docs` in the repository.

The document pages will be generated in the folder `docs/build/1/` (which is ignored by `git`) in the repository.

To instantiate and build the documentation, run the following command under the *__root directory of the repository__* you are working on:

!!! note "Requirements"
    You need to install `Node.js` and `npm` first.

```shell
make docs
```

This command will automatically rebuild `Julia` and run the script located in `docs/make.jl` (should be able to build the necessary files for the documentation).

One can also skip several processes in documentation build by adding arguments to the `make docs` command. For example,

```shell
make docs DOCTEST=false # skip doc tests
make docs DRAFT=true    # disable cell evaluation
```

To read the documentation in a browser, you can run the following command:

```shell
make vitepress
```

This will start a local Vitepress site of documentation at `http://localhost:5173` in your computer.

### [Release notes](@id doc-Contribute:Release-Notes)

The release notes of each version are generated from the pull requests (PRs), so there is no changelog file to update. When you open a PR, describe the change for the users of the package in the `Release notes` section of the PR description. One or two sentences are usually enough, and the PR number is added automatically. For example:

```markdown
## Release notes
`hilbert_dist` now returns a real number instead of a complex one.
```

If the PR contains several changes, write them as a list. See also the [ChangeLog page](@ref ChangeLog) for more examples.

One of the maintainers will then add a label to the PR, which selects where the change appears in the release notes:

- `breaking`: changes that can break the code of the users. Please also explain how to update the code.
- `enhancement`: new features and improvements.
- `bug`: bug fixes.

If the change is not relevant for the users (e.g., a change in the CI pipelines), the label `Skip ChangeLog` is used instead, and the PR will not appear in the release notes.

## [Release a new version](@id doc-Contribute:Release)

This section is for the maintainers of `QuantumToolbox.jl`.

1. Run the [`Bump Version`](https://github.com/qutip/QuantumToolbox.jl/actions/workflows/bump-version.yml) workflow. It opens a PR with the new version numbers and, if `QuantumToolbox` is bumped, a draft of its release notes.
2. Edit the draft in the description of that PR: write a short introduction and polish the entries. Changes merged after the PR was opened must be added by hand. Then, merge the PR.
3. Register the new version by commenting on [this issue](https://github.com/qutip/QuantumToolbox.jl/issues/400), with the release notes at the end of the comment:

```markdown
@JuliaRegistrator register()

Release notes:

<paste the release notes here>
```

If the libraries are also bumped, register them first (e.g., with `@JuliaRegistrator register() subdir=lib/QuantumToolboxCore`). Each package must be available in the General registry before registering the ones that depend on it.

!!! note "Breaking releases"
    The release notes of a breaking release must contain the word "breaking" or "changelog", otherwise the registration is not merged automatically. This also applies to the libraries.

Once the registration is merged, `TagBot` creates the GitHub release with these release notes. They also appear in the [ChangeLog page](@ref ChangeLog), which is generated from the GitHub releases when the documentation is built. If you edit a release afterwards, re-run the `Documentation` workflow of its tag to update the page.
