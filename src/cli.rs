//! Command-line handling shared by every binary.
//!
//! Each binary declares its options once, as a [`Command`]. That one
//! declaration drives the `--help` text, the checking of the command line, and
//! the "a similar option exists" suggestion for a typo. Parsing is by hand to
//! keep the crate small.

use crate::shared::{Body, RNG};
use std::{collections::HashMap, str::FromStr, time::Instant};

pub const DEFAULT_N: usize = 100_000;
pub const DEFAULT_SEED: u64 = 0;
pub const DEFAULT_DT: f64 = 0.1;
pub const DEFAULT_TOTAL_TIME: f64 = 1.0;
pub const DEFAULT_HALF_WIDTH: f64 = 1.0;

/// The problem every binary solves: how many bodies, how they are scattered,
/// and how long to integrate.
#[derive(Clone)]
pub struct Problem {
    pub n: usize,
    pub seed: u64,
    pub dt: f64,
    pub total_time: f64,
    pub half_width: f64,
}

/// One option a command accepts.
pub struct Opt {
    /// The name without the leading `--`.
    pub name: &'static str,
    /// What the value is called in the help (`N`, `FILE`), or empty for a flag.
    pub metavar: &'static str,
    pub help: String,
}

impl Opt {
    /// An option that takes a value: `--name METAVAR`.
    pub fn value(name: &'static str, metavar: &'static str, help: impl Into<String>) -> Opt {
        Opt {
            name,
            metavar,
            help: help.into(),
        }
    }

    /// An option with no value: `--name`.
    pub fn flag(name: &'static str, help: impl Into<String>) -> Opt {
        Opt {
            name,
            metavar: "",
            help: help.into(),
        }
    }

    fn takes_value(&self) -> bool {
        !self.metavar.is_empty()
    }

    fn label(&self) -> String {
        if self.takes_value() {
            format!("--{} {}", self.name, self.metavar)
        } else {
            format!("--{}", self.name)
        }
    }
}

/// The options of the single-run binaries (`direct`, `bh`, `fmm`). The defaults
/// shown are the ones [`Args::problem`] uses.
pub fn problem_options() -> Vec<Opt> {
    vec![
        Opt::value("n", "N", format!("number of bodies (default {DEFAULT_N})")),
        Opt::value("seed", "S", format!("random seed (default {DEFAULT_SEED})")),
        Opt::value("dt", "DT", format!("time step (default {DEFAULT_DT:?})")),
        Opt::value(
            "total-time",
            "T",
            format!("simulated time (default {DEFAULT_TOTAL_TIME:?})"),
        ),
        Opt::value(
            "half-width",
            "W",
            format!("half-width of the cube the bodies fill (default {DEFAULT_HALF_WIDTH:?})"),
        ),
    ]
}

/// A binary's command line: its description and every option it accepts.
pub struct Command {
    /// What it does, shown at the top of the help.
    pub summary: &'static str,
    /// The usage line, without the word `Usage:`.
    pub usage: &'static str,
    pub options: Vec<Opt>,
    /// Whether bare arguments (such as file names) are allowed.
    pub positional: bool,
}

impl Command {
    /// The text printed for `--help`.
    pub fn help(&self) -> String {
        let help_label = "-h, --help";
        let labels: Vec<String> = self.options.iter().map(Opt::label).collect();
        let width = labels
            .iter()
            .map(String::len)
            .chain([help_label.len()])
            .max()
            .unwrap();
        let mut text = format!("{}\n\nUsage: {}\n\nOptions:\n", self.summary, self.usage);
        for (label, opt) in labels.iter().zip(&self.options) {
            text += &format!("  {label:<width$}  {}\n", opt.help);
        }
        text += &format!("  {help_label:<width$}  show this help and exit");
        text
    }

    /// Checks `argv` against the declared options.
    ///
    /// The error is the full message to show: an unknown option gets a
    /// "A similar option exists" line when one is close enough.
    pub fn parse(&self, argv: &[String]) -> Result<Args, String> {
        let mut values: HashMap<String, String> = HashMap::new();
        let mut positional: Vec<String> = Vec::new();
        let mut it = argv.iter().peekable();
        while let Some(token) = it.next() {
            let Some(name) = token.strip_prefix("--") else {
                if token.starts_with('-') && token.len() > 1 {
                    return Err(self.unknown(token));
                }
                if self.positional {
                    positional.push(token.clone());
                    continue;
                }
                return Err(failure(&format!("unexpected argument `{token}`")));
            };
            let Some(opt) = self.options.iter().find(|o| o.name == name) else {
                return Err(self.unknown(token));
            };
            if opt.takes_value() {
                match it.peek() {
                    Some(value) if !value.starts_with("--") => {
                        values.insert(name.to_string(), it.next().unwrap().clone());
                    }
                    _ => {
                        let what = opt.metavar;
                        return Err(failure(&format!(
                            "option `--{name}` needs a value ({what})"
                        )));
                    }
                }
            } else {
                values.insert(name.to_string(), "true".to_string());
            }
        }
        Ok(Args { values, positional })
    }

    /// The error for an option that is not declared.
    fn unknown(&self, token: &str) -> String {
        let names: Vec<&str> = self
            .options
            .iter()
            .map(|o| o.name)
            .chain(["help"])
            .collect();
        match suggest(token, &names) {
            Some(similar) => format!(
                "error: unexpected option `{token}`\n\n  A similar option exists: --{similar}\n\n{HINT}"
            ),
            None => failure(&format!("unexpected option `{token}`")),
        }
    }

    /// The parsed process arguments.
    ///
    /// Prints the help and exits with status 0 for `--help` or `-h`, which is
    /// checked first so it works even if the rest of the line is invalid. Prints
    /// the error and exits with status 2 if the command line is not valid.
    pub fn args(&self) -> Args {
        let argv: Vec<String> = std::env::args().skip(1).collect();
        if wants_help(&argv) {
            println!("{}", self.help());
            std::process::exit(0);
        }
        self.parse(&argv).unwrap_or_else(|message| {
            eprintln!("{message}");
            std::process::exit(2);
        })
    }
}

const HINT: &str = "For more information, try `--help`.";

fn failure(message: &str) -> String {
    format!("error: {message}\n\n{HINT}")
}

/// Whether `args` ask for help: `--help` or `-h` anywhere.
pub fn wants_help(args: &[String]) -> bool {
    args.iter().any(|a| a == "--help" || a == "-h")
}

/// The number of single-character edits (insert, delete, change, or swap two
/// neighbours) that turn `a` into `b`.
pub fn edit_distance(a: &str, b: &str) -> usize {
    let (a, b): (Vec<char>, Vec<char>) = (a.chars().collect(), b.chars().collect());
    let mut d = vec![vec![0usize; b.len() + 1]; a.len() + 1];
    for (i, row) in d.iter_mut().enumerate() {
        row[0] = i;
    }
    for j in 0..=b.len() {
        d[0][j] = j;
    }
    for i in 1..=a.len() {
        for j in 1..=b.len() {
            let change = usize::from(a[i - 1] != b[j - 1]);
            d[i][j] = (d[i - 1][j] + 1)
                .min(d[i][j - 1] + 1)
                .min(d[i - 1][j - 1] + change);
            if i > 1 && j > 1 && a[i - 1] == b[j - 2] && a[i - 2] == b[j - 1] {
                d[i][j] = d[i][j].min(d[i - 2][j - 2] + 1);
            }
        }
    }
    d[a.len()][b.len()]
}

/// The name in `names` closest to what was `typed`, if one is close enough.
///
/// Case, `_` against `-`, and the leading dashes are ignored. "Close enough" is
/// the rule the Rust compiler uses: at most a third of the typed name's length
/// (and at least 1) in edits. The first of equally close names wins.
pub fn suggest<'a>(typed: &str, names: &[&'a str]) -> Option<&'a str> {
    let normalize = |s: &str| s.trim_start_matches('-').to_lowercase().replace('_', "-");
    let typed = normalize(typed);
    let limit = typed.chars().count().max(3) / 3;
    names
        .iter()
        .map(|name| (edit_distance(&typed, &normalize(name)), *name))
        .filter(|(distance, _)| *distance <= limit)
        .min_by_key(|(distance, _)| *distance)
        .map(|(_, name)| name)
}

/// The parsed command line: option values and bare arguments.
pub struct Args {
    values: HashMap<String, String>,
    positional: Vec<String>,
}

impl Args {
    /// Reads `--key value` pairs and bare `--flag`s without checking them against
    /// a [`Command`]. A flag followed by another `--key`, or by nothing, reads as
    /// `true`. For tests; the binaries use [`Command::args`].
    #[cfg(test)]
    pub fn parse(args: impl IntoIterator<Item = String>) -> Args {
        let mut values: HashMap<String, String> = HashMap::new();
        let mut it = args.into_iter().peekable();
        while let Some(key) = it.next() {
            let key: &str = key
                .strip_prefix("--")
                .unwrap_or_else(|| panic!("expected --key, got `{key}`"));
            let value: String = match it.peek() {
                Some(next) if !next.starts_with("--") => it.next().unwrap(),
                _ => "true".to_string(),
            };
            values.insert(key.to_string(), value);
        }
        Args {
            values,
            positional: Vec::new(),
        }
    }

    /// The value of `--key` parsed as `T`, or `default` if it was not given.
    ///
    /// Panics if the value does not parse as `T`.
    pub fn get<T: FromStr>(&self, key: &str, default: T) -> T {
        match self.values.get(key) {
            None => default,
            Some(v) => v
                .parse()
                .unwrap_or_else(|_| panic!("could not parse --{key} {v}")),
        }
    }

    /// The bare arguments, in order.
    pub fn positional(&self) -> &[String] {
        &self.positional
    }

    /// The shared problem description.
    pub fn problem(&self) -> Problem {
        Problem {
            n: self.get("n", DEFAULT_N),
            seed: self.get("seed", DEFAULT_SEED),
            dt: self.get("dt", DEFAULT_DT),
            total_time: self.get("total-time", DEFAULT_TOTAL_TIME),
            half_width: self.get("half-width", DEFAULT_HALF_WIDTH),
        }
    }
}

impl Problem {
    /// The initial bodies: reproducible for a given `seed`.
    pub fn bodies(&self) -> Vec<Body> {
        let mut rng: RNG = RNG::new(self.seed);
        (0..self.n)
            .map(|_| Body::rand(&mut rng, self.half_width))
            .collect()
    }
}

/// Runs `simulate` on the problem's bodies and prints one summary line.
///
/// `label` names the method and its parameter, e.g. `fmm order=5`.
pub fn run(label: &str, problem: &Problem, simulate: impl FnOnce(&mut [Body])) {
    let mut bodies: Vec<Body> = problem.bodies();
    let start: Instant = Instant::now();
    simulate(&mut bodies);
    let elapsed = start.elapsed();
    println!("{label} n={} time={:?}", problem.n, elapsed);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn strings(list: &[&str]) -> Vec<String> {
        list.iter().map(|s| s.to_string()).collect()
    }

    fn args(list: &[&str]) -> Args {
        Args::parse(strings(list))
    }

    /// A command shaped like `bh`: one value option, one flag, plus the problem options.
    fn command() -> Command {
        let mut options = vec![
            Opt::value("theta", "T", "opening angle"),
            Opt::flag("set-baseline", "save as the baseline"),
        ];
        options.extend(problem_options());
        Command {
            summary: "demo: a test command.",
            usage: "demo [OPTIONS]",
            options,
            positional: false,
        }
    }

    fn parse(list: &[&str]) -> Result<Args, String> {
        command().parse(&strings(list))
    }

    // ---- --help

    #[test]
    fn help_is_asked_for_by_either_spelling_anywhere() {
        assert!(wants_help(&strings(&["--help"])));
        assert!(wants_help(&strings(&["-h"])));
        assert!(wants_help(&strings(&["--n", "5", "--help"])));
    }

    #[test]
    fn ordinary_arguments_do_not_ask_for_help() {
        assert!(!wants_help(&strings(&[])));
        assert!(!wants_help(&strings(&["--n", "5", "--set-baseline"])));
        assert!(!wants_help(&strings(&["--helpful", "x"])));
    }

    #[test]
    fn the_help_lists_every_option_with_its_value_name_and_the_help_option() {
        let help = command().help();
        assert!(help.starts_with("demo: a test command.\n\nUsage: demo [OPTIONS]"));
        for line in [
            "--theta T",
            "--set-baseline",
            "--n N",
            "--half-width W",
            "-h, --help",
        ] {
            assert!(help.contains(line), "{line} missing:\n{help}");
        }
    }

    #[test]
    fn the_help_columns_line_up() {
        let help = command().help();
        // the column where each option's description starts
        let columns: Vec<usize> = help
            .lines()
            .filter(|l| l.starts_with("  -"))
            .map(|l| {
                let label_end = 4 + l[4..].find("  ").unwrap();
                label_end + (l[label_end..].len() - l[label_end..].trim_start().len())
            })
            .collect();
        assert!(
            columns.windows(2).all(|w| w[0] == w[1]),
            "{columns:?}\n{help}"
        );
    }

    #[test]
    fn the_documented_defaults_are_the_real_ones() {
        let p = args(&[]).problem();
        let help = command().help();
        for expected in [
            format!("(default {})", p.n),
            format!("(default {})", p.seed),
            format!("(default {:?})", p.dt),
            format!("(default {:?})", p.total_time),
            format!("(default {:?})", p.half_width),
        ] {
            assert!(help.contains(&expected), "{expected} not in help:\n{help}");
        }
    }

    // ---- valid command lines

    #[test]
    fn key_value_pairs_are_parsed_by_type() {
        let a = parse(&["--n", "500", "--theta", "0.25"]).unwrap();
        assert_eq!(a.get::<usize>("n", 0), 500);
        assert_eq!(a.get::<f64>("theta", 0.0), 0.25);
    }

    #[test]
    fn missing_options_fall_back_to_the_default() {
        assert_eq!(parse(&[]).unwrap().get::<usize>("n", 7), 7);
    }

    #[test]
    fn a_flag_reads_as_true_and_does_not_swallow_the_next_option() {
        let a = parse(&["--set-baseline", "--n", "10"]).unwrap();
        assert!(a.get("set-baseline", false));
        assert_eq!(a.get::<usize>("n", 0), 10);
    }

    #[test]
    fn a_negative_number_is_a_value_not_an_option() {
        let a = parse(&["--theta", "-1.5"]).unwrap();
        assert_eq!(a.get::<f64>("theta", 0.0), -1.5);
    }

    #[test]
    fn the_problem_defaults_match_the_documented_ones() {
        let p = args(&[]).problem();
        assert_eq!((p.n, p.seed), (100_000, 0));
        assert_eq!((p.dt, p.total_time, p.half_width), (0.1, 1.0, 1.0));
    }

    #[test]
    fn the_same_seed_gives_the_same_bodies() {
        let p = args(&["--n", "20", "--seed", "3"]).problem();
        assert_eq!(p.bodies(), p.bodies());
        let q = args(&["--n", "20", "--seed", "4"]).problem();
        assert_ne!(p.bodies(), q.bodies());
    }

    // ---- invalid command lines

    #[test]
    fn a_typo_is_rejected_with_the_similar_option() {
        let err = parse(&["--theat", "0.5"]).err().unwrap();
        assert!(err.contains("unexpected option `--theat`"), "{err}");
        assert!(err.contains("A similar option exists: --theta"), "{err}");
        assert!(err.contains("try `--help`"), "{err}");
    }

    #[test]
    fn an_option_that_resembles_nothing_gets_no_suggestion() {
        let err = parse(&["--xyzzy"]).err().unwrap();
        assert!(err.contains("unexpected option `--xyzzy`"), "{err}");
        assert!(!err.contains("similar"), "{err}");
    }

    #[test]
    fn the_message_for_a_typo_has_the_expected_shape() {
        let err = parse(&["--theat"]).err().unwrap();
        assert_eq!(
            err,
            "error: unexpected option `--theat`\n\n  A similar option exists: --theta\n\nFor more information, try `--help`."
        );
    }

    #[test]
    fn help_itself_can_be_suggested() {
        assert!(parse(&["--hlep"]).err().unwrap().contains("--help"));
    }

    #[test]
    fn an_option_that_needs_a_value_says_so_when_it_has_none() {
        let at_end = parse(&["--theta"]).err().unwrap();
        assert!(
            at_end.contains("option `--theta` needs a value (T)"),
            "{at_end}"
        );
        let before_another = parse(&["--theta", "--n", "5"]).err().unwrap();
        assert!(before_another.contains("needs a value"), "{before_another}");
    }

    #[test]
    fn a_stray_value_is_rejected_when_no_bare_arguments_are_allowed() {
        let err = parse(&["--n", "5", "oops"]).err().unwrap();
        assert!(err.contains("unexpected argument `oops`"), "{err}");
    }

    #[test]
    fn a_value_given_to_a_flag_is_a_stray_argument() {
        let err = parse(&["--set-baseline", "yes"]).err().unwrap();
        assert!(err.contains("unexpected argument `yes`"), "{err}");
    }

    #[test]
    fn a_single_dash_option_is_unknown() {
        let err = parse(&["-x"]).err().unwrap();
        assert!(err.contains("unexpected option `-x`"), "{err}");
    }

    #[test]
    fn bare_arguments_are_collected_when_allowed() {
        let command = Command {
            positional: true,
            ..command()
        };
        let a = command
            .parse(&strings(&["a.csv", "--n", "5", "b.csv"]))
            .unwrap();
        assert_eq!(a.positional(), ["a.csv", "b.csv"]);
        assert_eq!(a.get::<usize>("n", 0), 5);
    }

    // ---- suggestions

    #[test]
    fn edit_distance_counts_each_kind_of_edit_once() {
        assert_eq!(edit_distance("theta", "theta"), 0);
        assert_eq!(edit_distance("theta", "thetas"), 1); // insert
        assert_eq!(edit_distance("thetas", "theta"), 1); // delete
        assert_eq!(edit_distance("theta", "thota"), 1); // change
        assert_eq!(edit_distance("theta", "theat"), 1); // swap neighbours
        assert_eq!(edit_distance("kitten", "sitting"), 3);
        assert_eq!(edit_distance("", "abc"), 3);
        assert_eq!(edit_distance("abc", ""), 3);
    }

    #[test]
    fn common_typos_find_their_option() {
        let names = [
            "theta",
            "order",
            "steps",
            "total-time",
            "half-width",
            "help",
        ];
        assert_eq!(suggest("--theat", &names), Some("theta")); // swapped letters
        assert_eq!(suggest("--thta", &names), Some("theta")); // missing letter
        assert_eq!(suggest("--oder", &names), Some("order"));
        assert_eq!(suggest("--stpes", &names), Some("steps"));
        assert_eq!(suggest("--hlep", &names), Some("help"));
    }

    #[test]
    fn case_and_underscores_are_forgiven() {
        let names = ["theta", "total-time"];
        assert_eq!(suggest("--THETA", &names), Some("theta"));
        assert_eq!(suggest("--total_time", &names), Some("total-time"));
    }

    #[test]
    fn something_far_away_gets_no_suggestion() {
        let names = ["theta", "order", "steps"];
        assert_eq!(suggest("--xyzzy", &names), None);
        assert_eq!(suggest("--completely-different", &names), None);
    }

    #[test]
    fn a_short_typo_may_differ_by_one_edit_but_not_two() {
        // the limit is a third of the typed length, never below 1
        assert_eq!(suggest("--ns", &["n"]), Some("n"));
        assert_eq!(suggest("--nq", &["ns"]), Some("ns"));
        assert_eq!(suggest("--xx", &["ns"]), None);
    }

    #[test]
    fn a_longer_typo_may_differ_by_more_edits() {
        // 9 letters allows 3 edits
        assert_eq!(suggest("--half-widht", &["half-width"]), Some("half-width"));
        assert_eq!(suggest("--halfwidth", &["half-width"]), Some("half-width"));
    }

    #[test]
    fn the_first_of_two_equally_close_names_wins() {
        assert_eq!(suggest("--tx", &["ta", "tb"]), Some("ta"));
    }

    #[test]
    fn no_candidates_means_no_suggestion() {
        assert_eq!(suggest("--theta", &[]), None);
    }
}
