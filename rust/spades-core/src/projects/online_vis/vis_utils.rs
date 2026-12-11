// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

pub fn is_number(value: &str) -> bool {
    !value.is_empty() && value.bytes().all(|byte| byte.is_ascii_digit())
}

pub fn get_int(value: &str) -> Option<i32> {
    value.parse().ok()
}

pub fn split_in_tokens(value: &str) -> impl Iterator<Item = &str> {
    value.split_whitespace()
}
