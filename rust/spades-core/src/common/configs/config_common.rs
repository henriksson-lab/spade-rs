// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.
// INFO grammar follows Boost.PropertyTree (Copyright 2002-2006 Marcin
// Kalicinski), distributed under the Boost Software License, Version 1.0.

use std::fmt::Display;
use std::fs::{File, OpenOptions};
use std::io::{self, BufRead, BufReader, Write};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct InfoTree {
    data: String,
    children: Vec<(String, InfoTree)>,
}

impl InfoTree {
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        read_info(path.as_ref(), 0)
    }

    pub fn child(&self, path: &str) -> Option<&Self> {
        let mut node = self;
        for key in path.split('.') {
            node = &node.children.iter().find(|(name, _)| name == key)?.1;
        }
        Some(node)
    }

    pub fn children(&self) -> &[(String, InfoTree)] {
        &self.children
    }
    pub fn data(&self) -> &str {
        &self.data
    }
    pub fn contains_direct(&self, key: &str) -> bool {
        self.children.iter().any(|(name, _)| name == key)
    }

    pub fn get_optional<T: InfoValue>(&self, key: &str) -> io::Result<Option<T>> {
        self.child(key)
            .map(|child| {
                T::from_info(child.data())
                    .ok_or_else(|| invalid(format!("invalid value for {key}: {:?}", child.data())))
            })
            .transpose()
    }

    pub fn get<T: InfoValue>(&self, key: &str) -> io::Result<T> {
        self.get_optional(key)?
            .ok_or_else(|| invalid(format!("missing configuration key: {key}")))
    }
}

pub trait InfoValue: Sized {
    fn from_info(value: &str) -> Option<Self>;
}

macro_rules! info_scalar {
    ($($kind:ty),+ $(,)?) => {
        $(impl InfoValue for $kind {
            fn from_info(value: &str) -> Option<Self> { value.trim_ascii().parse().ok() }
        })+
    };
}

info_scalar!(u8, u16, u32, u64, usize, i8, i16, i32, i64, isize, f32, f64);

impl InfoValue for bool {
    fn from_info(value: &str) -> Option<Self> {
        match value.trim_ascii() {
            "0" | "false" => Some(false),
            "1" | "true" => Some(true),
            _ => None,
        }
    }
}

impl InfoValue for String {
    fn from_info(value: &str) -> Option<Self> {
        Some(value.to_owned())
    }
}

impl InfoValue for PathBuf {
    fn from_info(value: &str) -> Option<Self> {
        Some(value.into())
    }
}

pub fn load<T: InfoValue>(
    value: &mut T,
    tree: &InfoTree,
    key: &str,
    complete: bool,
) -> io::Result<()> {
    if complete || tree.contains_direct(key) {
        *value = tree.get(key)?;
    }
    Ok(())
}

pub fn load_optional<T: InfoValue>(
    value: &mut Option<T>,
    tree: &InfoTree,
    key: &str,
    complete: bool,
) -> io::Result<()> {
    if complete || tree.contains_direct(key) {
        *value = Some(tree.get(key)?);
    }
    Ok(())
}

pub fn load_child<T>(
    value: &mut T,
    tree: &InfoTree,
    key: &str,
    complete: bool,
    load: impl FnOnce(&mut T, &InfoTree, bool) -> io::Result<()>,
) -> io::Result<()> {
    if complete || tree.contains_direct(key) {
        let child = tree
            .child(key)
            .ok_or_else(|| invalid(format!("missing configuration section: {key}")))?;
        load(value, child, complete)?;
    }
    Ok(())
}

pub fn load_optional_child<T: Default>(
    value: &mut Option<T>,
    tree: &InfoTree,
    key: &str,
    complete: bool,
    load: impl FnOnce(&mut T, &InfoTree, bool) -> io::Result<()>,
) -> io::Result<()> {
    if complete || tree.contains_direct(key) {
        let mut child = T::default();
        load_child(&mut child, tree, key, complete, load)?;
        *value = Some(child);
    }
    Ok(())
}

pub fn load_items<T>(
    values: &mut Vec<T>,
    tree: &InfoTree,
    key: &str,
    complete: bool,
    mut load: impl FnMut(&InfoTree, bool) -> io::Result<T>,
) -> io::Result<()> {
    let count_key = format!("{key}.count");
    if complete || tree.contains_direct(&count_key) {
        let count = tree.get::<usize>(&count_key)?;
        for i in 0..count {
            let item_key = format!("{key}.item_{i}");
            let item = tree
                .child(&item_key)
                .ok_or_else(|| invalid(format!("missing configuration item: {item_key}")))?;
            values.push(load(item, complete)?);
        }
    }
    Ok(())
}

pub fn load_vector<T: InfoValue>(
    values: &mut Vec<T>,
    tree: &InfoTree,
    key: &str,
) -> io::Result<()> {
    if let Some(value) = tree.get_optional(key)? {
        values.push(value);
        return Ok(());
    }
    for i in 1.. {
        let indexed = format!("{key}#{i}");
        let value = match tree.get_optional(&indexed)? {
            Some(value) => value,
            None => match tree.get_optional(&format!("{key}.{i}"))? {
                Some(value) => value,
                None => break,
            },
        };
        values.push(value);
    }
    Ok(())
}

pub fn load_param<T: InfoValue>(path: &Path, key: &str) -> io::Result<Option<T>> {
    InfoTree::from_path(path)?.get_optional(key)
}

pub fn write_param(path: &Path, key: &str, value: impl Display) -> io::Result<()> {
    let mut output = OpenOptions::new().create(true).append(true).open(path)?;
    writeln!(output, "{key}\t{value}")
}

pub fn write_optional_param(path: &Path, key: &str, value: Option<impl Display>) -> io::Result<()> {
    if let Some(value) = value {
        write_param(path, key, value)?;
    }
    Ok(())
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum State {
    Key,
    Data,
    Continuation,
}

fn read_info(path: &Path, depth: usize) -> io::Result<InfoTree> {
    if depth > 100 {
        return Err(invalid("configuration include depth too large"));
    }
    let mut stack = vec![InfoTree::default()];
    let mut state = State::Key;
    let mut has_last = false;
    for (number, line) in BufReader::new(File::open(path)?).lines().enumerate() {
        let line = line?;
        let mut line = line.trim_ascii_start();
        let result = if let Some(directive) = line.strip_prefix('#') {
            read_directive(path, directive, depth).map(|include| {
                stack
                    .last_mut()
                    .expect("root node")
                    .children
                    .extend(include.children);
            })
        } else {
            parse_line(&mut line, &mut stack, &mut state, &mut has_last)
        };
        result.map_err(|error| {
            io::Error::new(
                error.kind(),
                format!("{}:{}: {error}", path.display(), number + 1),
            )
        })?;
    }
    if stack.len() != 1 {
        return Err(invalid(format!("{}: unmatched {{", path.display())));
    }
    if state == State::Continuation {
        return Err(invalid(format!(
            "{}: expected continuation",
            path.display()
        )));
    }
    Ok(stack.pop().expect("root node"))
}

fn read_directive(path: &Path, text: &str, depth: usize) -> io::Result<InfoTree> {
    let mut text = text.trim_ascii_start();
    if read_word(&mut text)? != "include" {
        return Err(invalid("unknown INFO directive"));
    }
    let (name, more) = read_string(&mut text)?;
    if more || !text.is_empty() {
        return Err(invalid("expected end of line after include"));
    }
    let include = path.parent().unwrap_or_else(|| Path::new("")).join(name);
    read_info(&include, depth + 1)
}

fn parse_line(
    text: &mut &str,
    stack: &mut Vec<InfoTree>,
    state: &mut State,
    has_last: &mut bool,
) -> io::Result<()> {
    loop {
        *text = text.trim_ascii_start();
        if text.is_empty() || text.starts_with(';') {
            if *state == State::Data {
                *state = State::Key;
            }
            return Ok(());
        }
        if *state != State::Continuation {
            if let Some(rest) = text.strip_prefix('{') {
                if !*has_last {
                    return Err(invalid("unexpected {"));
                }
                stack.push(InfoTree::default());
                *has_last = false;
                *state = State::Key;
                *text = rest;
                continue;
            }
            if let Some(rest) = text.strip_prefix('}') {
                if stack.len() == 1 {
                    return Err(invalid("unmatched }"));
                }
                let branch = stack.pop().expect("child node");
                stack
                    .last_mut()
                    .expect("parent node")
                    .children
                    .last_mut()
                    .expect("branch key")
                    .1
                    .children = branch.children;
                *has_last = false;
                *state = State::Key;
                *text = rest;
                continue;
            }
        }
        let children = &mut stack.last_mut().expect("active node").children;
        match *state {
            State::Key => {
                let (key, continuation) = read_token(text)?;
                if continuation {
                    return Err(invalid("INFO keys cannot have a continuation"));
                }
                children.push((key, InfoTree::default()));
                *has_last = true;
                *state = State::Data;
            }
            State::Data | State::Continuation => {
                let continued = *state == State::Continuation;
                let (data, more) = if continued {
                    read_string(text)?
                } else {
                    read_token(text)?
                };
                let dest = &mut children.last_mut().expect("preceding key").1.data;
                if continued {
                    dest.push_str(&data);
                } else {
                    *dest = data;
                }
                *state = if more {
                    State::Continuation
                } else {
                    State::Key
                };
            }
        }
    }
}

fn read_token(text: &mut &str) -> io::Result<(String, bool)> {
    if text.starts_with('"') {
        read_string(text)
    } else {
        read_word(text).map(|word| (word, false))
    }
}

fn read_word(text: &mut &str) -> io::Result<String> {
    *text = text.trim_ascii_start();
    let n = text
        .find(|c: char| c.is_ascii_whitespace() || c == ';')
        .unwrap_or(text.len());
    let (word, rest) = text.split_at(n);
    *text = rest;
    expand_escapes(word)
}

fn read_string(text: &mut &str) -> io::Result<(String, bool)> {
    let quoted = text
        .trim_ascii_start()
        .strip_prefix('"')
        .ok_or_else(|| invalid("expected opening quote"))?;
    let mut escaped = false;
    for (i, c) in quoted.char_indices() {
        if c == '"' && !escaped {
            *text = quoted[i + 1..].trim_ascii_start();
            if let Some(rest) = text.strip_prefix('\\') {
                let rest = rest.trim_ascii_start();
                if !rest.is_empty() && !rest.starts_with(';') {
                    return Err(invalid("expected end of line after continuation"));
                }
                *text = rest;
                return Ok((expand_escapes(&quoted[..i])?, true));
            }
            return Ok((expand_escapes(&quoted[..i])?, false));
        }
        escaped = !escaped && c == '\\';
    }
    Err(invalid("expected closing quote"))
}

fn expand_escapes(input: &str) -> io::Result<String> {
    let mut output = String::new();
    let mut chars = input.chars();
    while let Some(c) = chars.next() {
        if c != '\\' {
            output.push(c);
            continue;
        }
        let next = chars
            .next()
            .ok_or_else(|| invalid("character expected after backslash"))?;
        output.push(match next {
            '0' => '\0',
            'a' => '\x07',
            'b' => '\x08',
            'f' => '\x0c',
            'n' => '\n',
            'r' => '\r',
            't' => '\t',
            'v' => '\x0b',
            '\\' | '\'' | '"' => next,
            _ => return Err(invalid(format!("unknown INFO escape \\{next}"))),
        });
    }
    Ok(output)
}
