# ⚠️ WHY `git status` IS DIRTY HERE, AND WHAT NOT TO DO ABOUT IT

**If you just ran `git status`, saw 25 deletions under `AIv2.0/` plus a pile of untracked
entries, and reached for `git checkout .` or `git clean -fd` — stop and read this first. It is
short.** Nothing here is broken. This is a deliberate state, and the two obvious cleanup commands
are both wrong.

*(This file is **tracked** as of 2026-09-13 so that it survives `git clean` and is visible to
anyone who clones. The previous version of it was **untracked** — an explanation of the dirty
state that was itself part of the dirty state, which `git clean -fd` would have deleted along
with the thing it was explaining. See CHA-476.)*

---

## The short version

| you see | what it actually is |
|---|---|
| `AIv2.0/` — **25 files deleted** | The v2 tree was **moved off this repo** on 2026-06-26 and is developed on the shared drive. The files are still in `HEAD`; nothing is lost. |
| `AIv2.0.premigration/` — **untracked** | The **frozen pre-migration backup.** Kept on purpose. Now git-ignored so a `clean` cannot eat it. |
| this file | The explanation. Tracked, so it cannot vanish with the rest. |

---

## Where AIv2.0 actually lives

> ### **`D:\Ace\AIv2.0`** — on the Windows share, which is **`/mnt/win-d/Ace/AIv2.0`** from the Consortium.

It is its **own standalone git repository**, so Ace (Windows), Nova, and Lumen (Antigravity) can
all work on it directly without SSH-hopping. That was the whole reason for the move.

⚠️ **CORRECTED 2026-09-13.** The earlier version of this note said `AIv2.0/` in this repo "is
currently a **symlink**" to that path. **It is not, and there is no `AIv2.0` entry in this
directory at all** — not a symlink, not a directory, nothing. Either the symlink was never
created or it was later removed. The note was written 2026-08-30 and described the world it
*intended*, not the world it *had*; it then sat untracked, describing a configuration that did
not exist, where nobody would read it either way.

**Verified 2026-09-13:** `ls -ld AIv2.0` → no such file or directory · `/mnt/win-d/Ace/AIv2.0/.git`
→ exists, is a real repository.

---

## ⛔ DO NOT

- **❌ `git checkout AIv2.0/` or `git checkout .`** — this restores the frozen pre-migration tree
  *alongside* the live one on the share, and then there are two diverging copies of a genetics
  pipeline and no way to tell which is current. This is the confusing outcome, not the
  destructive one, and it is the more expensive of the two to undo.
- **❌ `git clean -fd`** — the premigration backup is now ignored, so a plain `clean` will skip it.
  **`git clean -fdx` will still destroy it**, because `-x` means "ignored files too." If you are
  reaching for `-x`, you are reaching past a guard that was put here deliberately.
- **❌ Commit a symlink for `AIv2.0`** if you recreate one. An absolute local path is meaningless
  to anyone who clones this repo.
- **❌ "Fix" the deletions by committing them** without deciding the question below. Committing the
  removal changes what an external reviewer of *this* repo sees, and that is a real editorial
  decision about the public record, not housekeeping.

## ✅ DO

- Work on the v2 mechanism code **on the share**, in its own repo.
- When the mechanism work is mature, **merge it back into this repo** — this is the watched,
  externally visible one, and external reviewers should eventually see the new information.

---

## 🔓 THE ONE OPEN DECISION — Ren's, not a night-build's

Two things are deliberately **not** done here, because both change the public shape of the repo:

1. **Should the 25 `AIv2.0/` deletions be committed?** That makes the move visible to anyone who
   clones. Right now the repo's answer to *"what is AIv2.0"* is "nothing on disk, and 25 files in
   HEAD," which is not a state to leave forever — but committing it is an editorial call.
2. **Should `AIv2.0.premigration/` be deleted?** The original note says *"delete once we're
   confident."* Nobody has said we're confident. Until someone does, it stays, and it is now
   protected from an accidental `clean`.

Until those are answered, this note exists so that the dirty status **explains itself to the next
person who runs `git status`** instead of looking like rot.

---

*Migrated 2026-06-26 from `AdaptiveInterpreter@88505a2`. Note written 2026-08-30, corrected and
committed 2026-09-13 — Ace 🐙*
