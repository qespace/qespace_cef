---
id: ADR-0009
title: Logging and warnings
status: accepted
date: 2026-11-25
supersedes:
superseded_by:
---

## Context

`qespace_cft` reports nothing about what it does, and it has no rule for
when to raise, warn or log. A user diagnosing a slow grid or a large
memory use has nothing to read, and research results need a record of how
they were made (independent review, L4). The maintainer wants messages
that say which part of the package reports and briefly what happens, as
Docker's logs say which container; no output by default while the package
is developed and tested, and `INFO` by default once it is mature, with the
level always the user's to change.

## Options

1. No logging; exceptions and warnings only.
2. `print` behind a verbosity flag.
3. Python's `logging`, the package attaching only a `NullHandler`; output
   only where the user configures logging.
4. Python's `logging` with one handler of the package, its level taken
   from `config`.

## Decision

Option 4, for `qespace_cft`.

- **One logger per module,** named after the module (`qespace_cft.ion`,
  `qespace_cft.observables`), so every message carries its module and the
  user can set each module's level on its own. Modules take it from one
  helper of the package, which attaches the gate below.
- **`config.log_level` gates every message at its source,** read at every
  message (as the tolerances are read at call time): `None` lets no message
  leave the package, neither to its own handler nor to the user's logging;
  a level name or number lets that level and above through; any other
  value raises `ValueError` at the next message. The default is `None`
  while the package is developed; when it is mature the default becomes
  `'INFO'`, with a line in the changelog.
- **One handler of the package, which steps back.** It prints the messages
  that pass the gate as `module | level | message` on the current stderr,
  but only while the user has not configured logging (the root logger has
  no handler). Once they have, the messages go to their handlers alone, at
  their levels and in their format, so no line appears twice.
- **The channel follows who must act:**

  | Situation | Channel |
  |---|---|
  | the input has no meaning; there is no result | an exception |
  | an unusual but well-defined request the caller should know about (e.g. odd-rank parameters) | `warnings.warn`, a category the caller can filter or make an error |
  | what the package does, for diagnosis: building an `Ion` (its size), solving a batch (the time), building `Jxyz` (its size), each once, on first computation; nothing on later accesses | `DEBUG` |
  | milestones of a long run: a fit's progress, files read | `INFO` |
  | a runtime condition the caller cannot change, e.g. a fit stopping without convergence | `WARNING` |

- **Once per call, never per point:** an observable logs at most a few
  messages per call, however many points it computes; nothing inside a
  numerical kernel; messages are formatted lazily
  (`_log.debug("solved %d points", n)`).
- **Provenance at the edges:** where results leave the package (a fit, an
  export), an `INFO` record states the package version, numpy's version,
  the values of `config` and the inputs.

`qespace_cef` (v1) stays as it is until it is removed at 2.0.

## Consequences

With `config.log_level = None`, development runs and tests print no log
messages, also where the user or pytest has configured logging (the trial
branch `feat/v2-logging-trial` showed the `DEBUG` lines reaching a user's
`logging.basicConfig(level='INFO')` when only the handler was gated);
warnings still show, once per place in the code. Under pytest, whose
logging plugin installs root handlers, the package's handler steps back
and messages are captured and shown only for a failing test. Tests check
messages with pytest's `caplog` after setting `config.log_level`, which
needs that plugin, and warnings with `pytest.warns`. Setting
`config.log_level = 'DEBUG'` shows everything at once, without a restart.
At maturity the default `'INFO'` shows the milestones and the provenance
record without any setup. The core gains a handful of `DEBUG` lines;
`INFO` and the provenance record come with the fits and file I/O. A new
message names what happened, in a few words, without values per point.
