// Every fixture under every flag set, with stdout, stderr, the exit code and
// the chrom.sizes files compared to tests/golden/. UPDATE_GOLDEN=1 rewrites
// them, and the diff then shows what a change did to the output.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::process::Command;

const FIXTURES: [&str; 4] = ["walks", "paths", "queries-first", "late-reference"];

const FLAG_SETS: [&[&str]; 12] = [
    &["--reference", "GRCh38#0"],
    &["--reference", "GRCh38"],
    &["--reference", "GRCh38", "--no-x"],
    &["--reference", "GRCh38", "--max-gap", "2"],
    &[
        "--reference",
        "GRCh38",
        "--min-block",
        "15",
        "--queries",
        "HG01123#1",
    ],
    &["--reference", "GRCh38", "--hold-queries"],
    &["--reference", "CHM13"],
    &[
        "--reference",
        "GRCh38",
        "--queries",
        "HG01109.1,,HG00097,nope#3",
    ],
    &["--reference", "HG01109#1"],
    &["--reference", "HG01123#1", "--no-x", "--max-gap", "0"],
    &["--ref", "GRCh38", "--max-g=-1"],
    &["--reference", "GRCh38", "--queries="],
];

fn without_timings(stderr: &str) -> String {
    stderr
        .lines()
        .map(|line| {
            let seconds = |text: &str| {
                text.strip_suffix('s')
                    .is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
            };
            match (line.rsplit_once("; "), line.split_once(" MB in ")) {
                (Some((head, tail)), _) if seconds(tail) => format!("{head}; Ns\n"),
                (_, Some((head, tail))) => {
                    let megabytes = head.rsplit_once("; ").map_or(head, |(before, _)| before);
                    let rest = tail.split_once(')').map_or("", |(_, rest)| rest);
                    format!("{megabytes}; N MB in Ns (N MB/s){rest}\n")
                }
                _ => format!("{line}\n"),
            }
        })
        .collect()
}

fn transcript(fixture: &str) -> String {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let gfa = data.join(format!("{fixture}.gfa"));
    let mut text = String::new();
    for (n, flags) in FLAG_SETS.iter().enumerate() {
        let sizes = std::env::temp_dir().join(format!(
            "gfa-to-pairwise-paf-golden-{}-{fixture}-{n}",
            std::process::id()
        ));
        let output = Command::new(env!("CARGO_BIN_EXE_gfa-to-pairwise-paf"))
            .arg(&gfa)
            .args(*flags)
            .arg("--chrom-sizes-dir")
            .arg(&sizes)
            .output()
            .unwrap();
        writeln!(
            text,
            "$ gfa-to-pairwise-paf {fixture}.gfa {}",
            flags.join(" ")
        )
        .unwrap();
        writeln!(text, "exit {}", output.status.code().unwrap()).unwrap();
        text += "stdout:\n";
        text += &String::from_utf8(output.stdout).unwrap();
        text += "stderr:\n";
        text += &without_timings(&String::from_utf8(output.stderr).unwrap());
        let mut files: Vec<_> = fs::read_dir(&sizes)
            .into_iter()
            .flatten()
            .map(|entry| entry.unwrap().path())
            .collect();
        files.sort();
        for file in files {
            writeln!(text, "{}:", file.file_name().unwrap().to_str().unwrap()).unwrap();
            text += &fs::read_to_string(&file).unwrap();
        }
        fs::remove_dir_all(&sizes).ok();
        text += "\n";
    }
    text
}

#[test]
fn output_matches_golden() {
    for fixture in FIXTURES {
        let golden = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/golden")
            .join(format!("{fixture}.txt"));
        let text = transcript(fixture);
        if std::env::var_os("UPDATE_GOLDEN").is_some() {
            fs::write(&golden, &text).unwrap();
        }
        assert_eq!(
            text,
            fs::read_to_string(&golden).unwrap_or_default(),
            "{fixture}: UPDATE_GOLDEN=1 cargo test --test golden rewrites it"
        );
    }
}
