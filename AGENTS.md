# Project rules

- Preserve the agreed scope in docs/REQUIREMENTS.md; a development milestone is not a completed release.
- Commit each verified logical change. Stage explicit paths only, never `git add .` or `git add -A`.
- Do not compute file hashes, make backup copies, create golden snapshots, or add throwaway probes.
- Do not modify third-party algorithms to improve scores. Document every methodology-changing adapter.
- Match validation to the changed subsystem; do not launch unrelated benchmark suites.
- New server files, environments, caches, temporary files, logs and outputs must stay inside `/data/linzishu/spatialmapkit`.
- Existing `/home/ug1128u9` code/environments may be read or invoked with bytecode and user caches redirected; never write there.
- Use existing WSL SSH gs150 connection; stop remote operations on disconnection. Long remote jobs require nohup/tmux and logs.
- No downloads by git clone. No dataset/output commits. No deletion of existing user data.
