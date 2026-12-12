"""Missing system tools must stop setup before downloads or environment changes."""

import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ("git", "curl", "wget")


@pytest.mark.parametrize("missing", [("git",), ("curl",), ("wget",), TOOLS])
def test_setup_reports_missing_tools_before_changing_environment(tmp_path, missing):
    tools = tmp_path / "bin"
    tools.mkdir()
    for name in set(TOOLS) - set(missing):
        stub = tools / name
        stub.write_text("#!/bin/sh\nexit 97\n")
        stub.chmod(0o755)
    prefix = tmp_path / "miniforge3"
    result = subprocess.run(
        [shutil.which("bash"), str(ROOT / "scripts/setup.sh")],
        env={"HOME": str(tmp_path), "PATH": str(tools), "MINIFORGE_DIR": str(prefix)},
        capture_output=True,
        text=True,
        timeout=5,
    )
    assert result.returncode == 1
    assert "Missing required command(s): " + " ".join(missing) in result.stderr
    assert "sudo apt-get install -y git curl wget ca-certificates" in result.stderr
    assert "Then rerun this installer." in result.stderr
    assert "[STEP" not in result.stdout
    assert not prefix.exists()
    assert not (tmp_path / ".bashrc").exists()


@pytest.mark.parametrize(
    "rel_path,guard",
    [
        ("scripts/setup.sh", 'if [[ "${IS_COLAB}" == "1" ]]; then'),
        ("src/colabmda/mlip/setup.sh", 'if [[ -d "/content" ]]; then'),
    ],
)
def test_colab_prompt_hook_shortens_long_drive_paths_only_when_interactive(
    tmp_path, rel_path, guard
):
    script = (ROOT / rel_path).read_text()
    assert guard in script
    marker = "colab_prompt.sh\" <<'EOF'\n"
    hook_body = script.split(marker, 1)[1].split("\nEOF", 1)[0]

    hook = tmp_path / "colab_prompt.sh"
    hook.write_text(hook_body + "\n")
    project = tmp_path / "content/drive/MyDrive/research/projects/trpcage-example"
    project.mkdir(parents=True)
    bash = shutil.which("bash")
    assert bash is not None

    # Interactive shell: full path collapses to folder basename (\W).
    interactive = subprocess.run(
        [
            bash,
            "-c",
            'PS1="(cmda) \\w# "; CONDA_PROMPT_MODIFIER="(cmda) "; '
            'source "$1"; printf "%s" "${PS1@P}"',
            "bash",
            str(hook),
        ],
        cwd=project,
        capture_output=True,
        text=True,
        check=True,
    )
    assert interactive.stdout in {
        "(cmda) trpcage-example$ ",
        "(cmda) trpcage-example# ",
    }

    # Raw PS1 retains literal \$ so root shells render '#' and users render '$'.
    raw_ps1 = subprocess.run(
        [
            bash,
            "-c",
            'PS1="(cmda) \\w# "; CONDA_PROMPT_MODIFIER="(cmda) "; '
            'source "$1"; printf "%s" "$PS1"',
            "bash",
            str(hook),
        ],
        cwd=project,
        capture_output=True,
        text=True,
        check=True,
    )
    assert raw_ps1.stdout == r"(cmda) \W\$ "

    # Non-interactive shell: PS1 must remain unset.
    noninteractive = subprocess.run(
        [
            bash,
            "-c",
            'unset PS1; CONDA_PROMPT_MODIFIER="(cmda) "; '
            'source "$1"; printf "%s" "${PS1-UNSET}"',
            "bash",
            str(hook),
        ],
        cwd=project,
        capture_output=True,
        text=True,
        check=True,
    )
    assert noninteractive.stdout == "UNSET"


def test_setup_rejects_modeller_placeholder_keys_and_checks_health():
    script = (ROOT / "scripts/setup.sh").read_text()
    fn = (
        "is_placeholder_modeller_key() {\n"
        + script.split("is_placeholder_modeller_key() {\n", 1)[1].split("\n}\n", 1)[0]
        + "\n}\n"
    )
    bash = shutil.which("bash")
    assert bash is not None

    for placeholder in (
        "",
        "YOUR_MODELLER_KEY",
        "YOUR_LICENSE_KEY",
        "YOUR_KEY",
        "<YOUR_MODELLER_KEY>",
        "<YOUR_LICENSE_KEY>",
    ):
        res = subprocess.run(
            [bash, "-c", fn + 'is_placeholder_modeller_key "$1"', "bash", placeholder],
            capture_output=True,
            text=True,
        )
        assert res.returncode == 0, f"Expected placeholder match for {placeholder!r}"

    real_like = subprocess.run(
        [bash, "-c", fn + 'is_placeholder_modeller_key "$1"', "bash", "FAKE_TEST_KEY"],
        capture_output=True,
        text=True,
    )
    assert real_like.returncode == 1
    assert "[WARN] MODELLER health check failed" in script
    assert "[WARN] KEY_MODELLER was written, but Modeller rejected" in script


def test_colab_setup_cli_rejects_placeholder_modeller_key(monkeypatch):
    from colabmda.remote import colab

    monkeypatch.setenv("KEY_MODELLER", "YOUR_MODELLER_KEY")
    monkeypatch.delenv("MODELLER_LICENSE", raising=False)
    monkeypatch.setattr(colab.sys.stdin, "isatty", lambda: False)

    with pytest.raises(ValueError, match="MODELLER requires KEY_MODELLER"):
        colab.colab_manager_cli(["setup", "--modeller", "-s", "test"])
