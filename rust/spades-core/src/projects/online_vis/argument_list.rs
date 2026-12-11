// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{self, Write};

use super::errors::{fire_bad_argument, fire_number_out_of_bounds};
use super::history::History;
use super::vis_utils::{is_number, split_in_tokens};

#[derive(Default)]
pub struct ArgumentList {
    options: BTreeMap<String, String>,
    short_options: BTreeSet<char>,
    arguments: Vec<String>,
}

impl ArgumentList {
    pub fn new(command: &str) -> Self {
        let mut result = Self::default();
        result.parse_arguments(
            split_in_tokens(command)
                .flat_map(|token| token.split([',', ';']))
                .filter(|token| !token.is_empty()),
        );
        result
    }

    pub fn option(&self, name: &str) -> &str {
        self.options.get(name).map_or("null", String::as_str)
    }

    pub fn contains(&self, short_option: char) -> bool {
        self.short_options.contains(&short_option)
    }

    pub fn get_all_arguments(&self) -> &[String] {
        &self.arguments
    }

    fn resolve_history_word(
        token: &str,
        history: &History,
        out: &mut dyn Write,
    ) -> io::Result<Option<String>> {
        let Some(selector) = token.strip_prefix('!') else {
            return Ok(Some(token.to_owned()));
        };
        let (distance, word) = if selector == "$" {
            ("1", "$")
        } else if let Some((distance, word)) = selector
            .strip_prefix('-')
            .unwrap_or(selector)
            .split_once(':')
        {
            let distance = if distance.is_empty() { "1" } else { distance };
            if !is_number(distance) {
                return Ok(Some(token.to_owned()));
            }
            (distance, word)
        } else {
            return Ok(Some(token.to_owned()));
        };
        let distance = distance.parse().unwrap_or(usize::MAX);
        let Some(previous) = history.previous(distance) else {
            fire_number_out_of_bounds(out, distance)?;
            return Ok(None);
        };
        let previous = Self::new(previous);
        let arg = if word == "$" {
            previous.arguments.last()
        } else {
            word.parse::<usize>()
                .ok()
                .and_then(|index| previous.arguments.get(index))
        };
        match arg {
            Some(arg) => Ok(Some(arg.clone())),
            None => {
                fire_bad_argument(out, token)?;
                Ok(None)
            }
        }
    }

    pub fn preprocess(
        &mut self,
        history: &History,
        out: &mut dyn Write,
    ) -> io::Result<Option<String>> {
        let mut arguments = Vec::with_capacity(self.arguments.len());
        for token in &self.arguments {
            let Some(token) = Self::resolve_history_word(token, history, out)? else {
                return Ok(None);
            };
            arguments.push(token);
        }
        self.arguments = arguments;
        if self.arguments.is_empty() {
            return Ok(None);
        }
        let mut processed = self.arguments.clone();
        processed.extend(
            self.options
                .iter()
                .map(|(name, value)| format!("--{name}={value}")),
        );
        processed.extend(self.short_options.iter().map(|option| format!("-{option}")));
        Ok(Some(processed.join(" ")))
    }

    fn parse_option(option: &str) -> (&str, &str) {
        option.split_once('=').unwrap_or((option, "true"))
    }

    fn parse_short_option(value: &str) -> impl Iterator<Item = char> {
        value.chars()
    }

    fn parse_arguments<'a>(&mut self, args: impl Iterator<Item = &'a str>) {
        for argument in args {
            if let Some(option) = argument.strip_prefix("--") {
                let (name, value) = Self::parse_option(option);
                self.options
                    .entry(name.to_owned())
                    .or_insert_with(|| value.to_owned());
            } else if let Some(option) = argument.strip_prefix('-') {
                self.short_options.extend(Self::parse_short_option(option));
            } else {
                self.arguments.push(argument.to_owned());
            }
        }
    }
}
