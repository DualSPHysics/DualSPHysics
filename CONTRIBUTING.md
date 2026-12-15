# Contributing

Thank you for contributing to DualSPHysics. Please coordinate non-trivial changes with the maintainers before opening a pull request or sending a patch. You can use a repository issue, [dualsphysics@gmail.com](mailto:dualsphysics@gmail.com), or another channel agreed with the project owners.

## General expectations

- Keep changes focused and explain the engineering reason for them.
- Preserve the existing source-tree layout and naming conventions.
- Update code, XML templates, examples and documentation together when behavior or user-facing configuration changes.
- Add or update Doxygen comments for new classes, public APIs and non-obvious algorithms.
- Include valid license headers in new source files.
- Verify that unrelated examples and existing features still work when the change touches shared solver behavior.

## Commit style

Write commit messages in English. Use a short imperative subject line and add a body when the change needs context, rationale or migration notes.

Good commit messages should explain what changed and why. The guidance in [How to Write a Git Commit Message](https://chris.beams.io/posts/git-commit/) is a useful reference.

## External pull requests

Before requesting review:

1. Build the affected solver configuration.
2. Run at least one representative case, and include the cases or commands used in the pull request description.
3. Check that new XML options are reflected in the corresponding files under [doc/xml_format](doc/xml_format).
4. Check that new behavior is mentioned in [CHANGELOG.md](CHANGELOG.md) when it affects users.
5. Contact [DualSPHysics Team](mailto:dualsphysics@gmail.com) or the maintainers when the change adds a major feature, modifies a coupling interface or changes file formats.

## Internal development notes

When a change modifies how DualSPHysics is configured or executed, update the project documentation in the same branch. This includes new command-line options, XML elements or attributes, restart data, output files, coupling behavior and build requirements.

For XML documentation, keep the templates aligned with what the parser actually reads. Do not document inactive, obsolete or unreachable XML constructs.

## Review checklist

- The change builds in the intended configuration.
- Runtime dependencies are documented when they are new or have moved.
- User-facing behavior is covered by XML templates, examples or release notes.
- The pull request separates functional changes from formatting-only changes where practical.
- Generated binaries or large artifacts are included only when the project maintainers explicitly expect them.
