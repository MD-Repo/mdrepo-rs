//! Reads the `_atom_site` table of an mmCIF, for `validate`'s check of a
//! SUBMITTED mmCIF structure (mdrepo-rs#141 part 1).
//!
//! Only what that check needs: the first data block's `_atom_site`, as a
//! loop or as single key-value items, row by row. Rows are handed to a
//! callback as borrowed slices of the text, never collected, so a
//! multi-million-atom file costs its text and one row.
//!
//! The CIF syntax handled (CIF 1.1, which mmCIF uses):
//! - `#` starts a comment, outside a quoted value;
//! - a value may be bare, `'quoted'` or `"quoted"` (the quote ends only
//!   where whitespace or the line's end follows it, so `'O5''` style names
//!   with a quote inside are read as the PDB writes them), or a text field
//!   from a line starting with `;` to the next line starting with `;`;
//! - tags (`_atom_site.Cartn_x`) and `loop_`/`data_` are matched without
//!   case, as CIF requires.

use anyhow::{Result, bail};
use std::ops::ControlFlow;

#[derive(Debug, PartialEq)]
enum Tok<'a> {
    Value(&'a str),
    Tag(&'a str),
    Loop,
    Data,
    /// save_, global_, stop_: CIF words mmCIF does not use here
    Other,
}

struct Tokens<'a> {
    text: &'a str,
    pos: usize,
    line: usize,
}

impl<'a> Tokens<'a> {
    fn new(text: &'a str) -> Self {
        Tokens {
            text,
            pos: 0,
            line: 1,
        }
    }

    fn at_line_start(&self) -> bool {
        self.pos == 0 || self.text.as_bytes()[self.pos - 1] == b'\n'
    }

    fn next_tok(&mut self) -> Result<Option<Tok<'a>>> {
        let bytes = self.text.as_bytes();
        loop {
            while self.pos < bytes.len() && bytes[self.pos].is_ascii_whitespace() {
                if bytes[self.pos] == b'\n' {
                    self.line += 1;
                }
                self.pos += 1;
            }
            if self.pos >= bytes.len() {
                return Ok(None);
            }
            let b = bytes[self.pos];
            if b == b';' && self.at_line_start() {
                let start = self.pos + 1;
                let Some(end) = self.text[start..].find("\n;") else {
                    bail!("line {}: a text field (;) is never closed", self.line);
                };
                let value = &self.text[start..start + end];
                self.line += value.matches('\n').count() + 1;
                self.pos = start + end + 2;
                return Ok(Some(Tok::Value(value.trim_end_matches('\r'))));
            }
            if b == b'#' {
                while self.pos < bytes.len() && bytes[self.pos] != b'\n' {
                    self.pos += 1;
                }
                continue;
            }
            if b == b'\'' || b == b'"' {
                let start = self.pos + 1;
                let mut i = start;
                loop {
                    if i >= bytes.len() || bytes[i] == b'\n' {
                        bail!(
                            "line {}: a quoted value ({}) is never closed",
                            self.line,
                            b as char
                        );
                    }
                    if bytes[i] == b
                        && (i + 1 == bytes.len() || bytes[i + 1].is_ascii_whitespace())
                    {
                        break;
                    }
                    i += 1;
                }
                self.pos = i + 1;
                return Ok(Some(Tok::Value(&self.text[start..i])));
            }
            let start = self.pos;
            while self.pos < bytes.len() && !bytes[self.pos].is_ascii_whitespace() {
                self.pos += 1;
            }
            let word = &self.text[start..self.pos];
            let lower = |prefix: &str| {
                word.len() >= prefix.len()
                    && word[..prefix.len()].eq_ignore_ascii_case(prefix)
            };
            return Ok(Some(if word.starts_with('_') {
                Tok::Tag(word)
            } else if word.eq_ignore_ascii_case("loop_") {
                Tok::Loop
            } else if lower("data_") {
                Tok::Data
            } else if lower("save_") || lower("global_") || lower("stop_") {
                Tok::Other
            } else {
                Tok::Value(word)
            }));
        }
    }
}

/// The column of `_atom_site.<name>`, for a tag in that category
fn atom_site_column(tag: &str) -> Option<&str> {
    const PREFIX: &str = "_atom_site.";
    (tag.len() > PREFIX.len() && tag[..PREFIX.len()].eq_ignore_ascii_case(PREFIX))
        .then(|| &tag[PREFIX.len()..])
}

// --------------------------------------------------
/// Hand each row of the first data block's `_atom_site` to `on_row`, with
/// the table's column names (as written, without `_atom_site.`). `on_row`
/// returns `ControlFlow::Break` to stop early.
///
/// Returns the column names, or None when the block has no `_atom_site`.
/// An error is a file that is not CIF as far as `_atom_site` goes: an
/// unclosed quote or text field, or a loop whose values do not fill its
/// rows.
pub fn read_atom_site<'a>(
    text: &'a str,
    mut on_row: impl FnMut(&[&'a str], &[&'a str]) -> ControlFlow<()>,
) -> Result<Option<Vec<&'a str>>> {
    let mut toks = Tokens::new(text);
    let mut blocks = 0;
    let mut pending: Option<Tok<'a>> = None;
    // `_atom_site.x value` items outside a loop: one atom
    let mut items: Vec<(&'a str, &'a str)> = vec![];

    loop {
        let tok = match pending.take() {
            Some(t) => Some(t),
            None => toks.next_tok()?,
        };
        let Some(tok) = tok else { break };
        match tok {
            Tok::Data => {
                blocks += 1;
                if blocks > 1 {
                    break;
                }
            }
            Tok::Loop => {
                let mut tags = vec![];
                let mut next = toks.next_tok()?;
                while let Some(Tok::Tag(t)) = next {
                    tags.push(t);
                    next = toks.next_tok()?;
                }
                let columns: Option<Vec<&str>> =
                    tags.iter().map(|t| atom_site_column(t)).collect();
                let mut row: Vec<&'a str> = vec![];
                let mut stopped = false;
                while let Some(Tok::Value(v)) = next {
                    if let Some(cols) = &columns
                        && !stopped
                    {
                        row.push(v);
                        if row.len() == cols.len() {
                            if on_row(cols, &row).is_break() {
                                stopped = true;
                            }
                            row.clear();
                        }
                    }
                    next = toks.next_tok()?;
                }
                if let Some(cols) = columns {
                    if !row.is_empty() {
                        bail!(
                            "the _atom_site loop ends part-way through a row: \
                             {} values left over for {} columns",
                            row.len(),
                            cols.len()
                        );
                    }
                    return Ok(Some(cols));
                }
                pending = next;
            }
            Tok::Tag(tag) => {
                let value = match toks.next_tok()? {
                    Some(Tok::Value(v)) => v,
                    other => {
                        // a tag with no value: not ours to judge unless ours
                        if atom_site_column(tag).is_some() {
                            bail!("{tag} has no value");
                        }
                        pending = other;
                        continue;
                    }
                };
                if let Some(col) = atom_site_column(tag) {
                    items.push((col, value));
                }
            }
            Tok::Value(_) | Tok::Other => {}
        }
    }

    if items.is_empty() {
        return Ok(None);
    }
    let (cols, row): (Vec<&str>, Vec<&str>) = items.into_iter().unzip();
    let _ = on_row(&cols, &row);
    Ok(Some(cols))
}

/// The index of `name` among `columns`, without case
pub fn column(columns: &[&str], name: &str) -> Option<usize> {
    columns.iter().position(|c| c.eq_ignore_ascii_case(name))
}

/// True when the text has CIF 1.1 small-molecule `_atom_site_` names (no
/// dot), which a `.cif` from crystallography software has in place of
/// mmCIF's `_atom_site.`
pub fn looks_like_small_molecule_cif(text: &str) -> bool {
    text.lines()
        .any(|line| line.len() > 11 && line[..11].eq_ignore_ascii_case("_atom_site_"))
}

// --------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;

    /// Column names and rows
    type Table = (Vec<String>, Vec<Vec<String>>);

    fn rows(text: &str) -> Result<Option<Table>> {
        let mut out = vec![];
        let cols = read_atom_site(text, |_, row| {
            out.push(row.iter().map(|v| v.to_string()).collect());
            ControlFlow::Continue(())
        })?;
        Ok(cols.map(|c| (c.iter().map(|s| s.to_string()).collect(), out)))
    }

    fn toks(text: &str) -> Vec<Tok<'_>> {
        let mut t = Tokens::new(text);
        let mut out = vec![];
        while let Some(tok) = t.next_tok().unwrap() {
            out.push(tok);
        }
        out
    }

    #[test]
    fn tokens_of_each_kind() {
        assert_eq!(
            toks("data_x loop_ _a.b 1 'x y' \"z\" save_ # gone\n"),
            vec![
                Tok::Data,
                Tok::Loop,
                Tok::Tag("_a.b"),
                Tok::Value("1"),
                Tok::Value("x y"),
                Tok::Value("z"),
                Tok::Other,
            ]
        );
    }

    #[test]
    fn keywords_are_matched_without_case() {
        assert_eq!(toks("DATA_X Loop_"), vec![Tok::Data, Tok::Loop]);
    }

    #[test]
    fn a_quote_inside_a_quoted_value_is_kept() {
        // the quote closes only before whitespace
        assert_eq!(toks("'O5'' x"), vec![Tok::Value("O5'"), Tok::Value("x")]);
        assert_eq!(toks("\"a\"b\""), vec![Tok::Value("a\"b")]);
    }

    #[test]
    fn a_hash_inside_a_value_is_not_a_comment() {
        assert_eq!(
            toks("a#b 'c # d'"),
            vec![Tok::Value("a#b"), Tok::Value("c # d")]
        );
    }

    #[test]
    fn a_text_field_is_one_value() {
        assert_eq!(
            toks("_t\n;line one\nline two\n;\n_u 1"),
            vec![
                Tok::Tag("_t"),
                Tok::Value("line one\nline two"),
                Tok::Tag("_u"),
                Tok::Value("1"),
            ]
        );
    }

    #[test]
    fn a_semicolon_inside_a_line_is_bare() {
        assert_eq!(toks("a;b ;c"), vec![Tok::Value("a;b"), Tok::Value(";c")]);
    }

    #[test]
    fn an_unclosed_quote_names_its_line() {
        let mut t = Tokens::new("a\nb 'c\n");
        t.next_tok().unwrap();
        t.next_tok().unwrap();
        let err = t.next_tok().unwrap_err().to_string();
        assert!(
            err.contains("line 2") && err.contains("never closed"),
            "{err}"
        );
    }

    #[test]
    fn an_unclosed_text_field_is_an_error() {
        let mut t = Tokens::new(";open\nand never closed\n");
        assert!(t.next_tok().unwrap_err().to_string().contains("text field"));
    }

    #[test]
    fn crlf_line_ends_are_whitespace() {
        assert_eq!(
            toks("data_x\r\n_a 1\r\n"),
            vec![Tok::Data, Tok::Tag("_a"), Tok::Value("1")]
        );
    }

    const LOOP: &str = "data_t
#
_cell.length_a 10.0
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.Cartn_x
ATOM 1 N 1.0
ATOM 2 \"C5'\" 2.0
HETATM 3
O 3.0
#
loop_
_other.a
x
";

    #[test]
    fn a_loop_row_by_row() {
        let (cols, rows) = rows(LOOP).unwrap().unwrap();
        assert_eq!(cols, vec!["group_PDB", "id", "label_atom_id", "Cartn_x"]);
        assert_eq!(rows.len(), 3);
        assert_eq!(rows[1], vec!["ATOM", "2", "C5'", "2.0"]);
        // a row may span lines
        assert_eq!(rows[2], vec!["HETATM", "3", "O", "3.0"]);
    }

    #[test]
    fn the_atom_site_loop_need_not_be_first() {
        let text = "data_t\nloop_\n_x.a\n_x.b\n1 2\n3 4\nloop_\n_atom_site.id\n\
                    _atom_site.Cartn_x\n1 5.0\n";
        let (_, rows) = rows(text).unwrap().unwrap();
        assert_eq!(rows, vec![vec!["1", "5.0"]]);
    }

    #[test]
    fn tags_are_matched_without_case() {
        let text = "data_t\nloop_\n_ATOM_SITE.ID\n_Atom_Site.CARTN_X\n1 5.0\n";
        let (cols, _) = rows(text).unwrap().unwrap();
        assert_eq!(cols, vec!["ID", "CARTN_X"]);
        assert_eq!(column(&["ID", "CARTN_X"], "Cartn_x"), Some(1));
    }

    #[test]
    fn single_items_are_one_atom() {
        let text =
            "data_t\n_atom_site.id 1\n_atom_site.Cartn_x 5.0\n_cell.length_a 3\n";
        let (cols, rows) = rows(text).unwrap().unwrap();
        assert_eq!(cols, vec!["id", "Cartn_x"]);
        assert_eq!(rows, vec![vec!["1", "5.0"]]);
    }

    #[test]
    fn no_atom_site_is_none() {
        assert!(
            rows("data_t\n_cell.length_a 10\nloop_\n_x.a\n1\n")
                .unwrap()
                .is_none()
        );
        assert!(rows("").unwrap().is_none());
    }

    #[test]
    fn atom_site_anisotrop_is_not_atom_site() {
        let text =
            "data_t\nloop_\n_atom_site_anisotrop.id\n_atom_site_anisotrop.U\n1 2\n";
        assert!(rows(text).unwrap().is_none());
    }

    #[test]
    fn only_the_first_block_is_read() {
        let text = "data_a\n_cell.x 1\ndata_b\nloop_\n_atom_site.id\n1\n";
        assert!(rows(text).unwrap().is_none());
    }

    #[test]
    fn a_short_last_row_is_an_error() {
        let text = "data_t\nloop_\n_atom_site.id\n_atom_site.Cartn_x\n1 5.0\n2\n";
        let err = rows(text).unwrap_err().to_string();
        assert!(err.contains("1 values left over for 2 columns"), "{err}");
    }

    #[test]
    fn a_tag_with_no_value_is_an_error() {
        let err = rows("data_t\n_atom_site.id\nloop_\n")
            .unwrap_err()
            .to_string();
        assert!(err.contains("_atom_site.id has no value"), "{err}");
    }

    #[test]
    fn reading_can_stop_early() {
        let mut seen = 0;
        let cols = read_atom_site(LOOP, |_, _| {
            seen += 1;
            ControlFlow::Break(())
        })
        .unwrap();
        assert_eq!(seen, 1);
        assert!(cols.is_some());
    }

    #[test]
    fn a_small_molecule_cif_is_recognised() {
        let text = "data_x\nloop_\n_atom_site_label\n_atom_site_fract_x\nC1 0.1\n";
        assert!(looks_like_small_molecule_cif(text));
        assert!(rows(text).unwrap().is_none());
        assert!(!looks_like_small_molecule_cif(LOOP));
    }
}
