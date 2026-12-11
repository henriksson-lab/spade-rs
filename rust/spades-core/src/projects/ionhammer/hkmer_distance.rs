// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use super::err_helper_table::{Hint, get_hint};
use super::h_seq::HomopolymerRun;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum IonEventType {
    Mismatch,
    BaseInsertion,
    RunInsertion,
    BaseDeletion,
    RunDeletion,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct IonPairAlignEvent {
    pub event_type: IonEventType,
    pub x_iter: usize,
    pub y_iter: usize,
    pub length: u32,
}

pub struct IonPairAligner<'a, 'b> {
    x: &'a [HomopolymerRun],
    y: &'b [HomopolymerRun],
    x_it: usize,
    y_it: usize,
    cx: HomopolymerRun,
    cy: HomopolymerRun,
    end_diff: i32,
    at_the_start: bool,
    front: Option<IonPairAlignEvent>,
}

impl<'a, 'b> IonPairAligner<'a, 'b> {
    pub fn new(x: &'a [HomopolymerRun], y: &'b [HomopolymerRun]) -> Self {
        let mut aligner = Self {
            x,
            y,
            x_it: 0,
            y_it: 0,
            cx: x.first().copied().unwrap_or_default(),
            cy: y.first().copied().unwrap_or_default(),
            end_diff: 0,
            at_the_start: true,
            front: None,
        };
        aligner.pop_front();
        aligner
    }

    pub fn empty(&self) -> bool {
        self.front.is_none()
    }

    pub fn front(&self) -> IonPairAlignEvent {
        self.front.expect("ion pair alignment event")
    }

    pub fn end_diff(&self) -> i32 {
        self.end_diff
    }

    fn check_for_zero_length_runs(&mut self) -> bool {
        if self.x_it == self.x.len() || self.y_it == self.y.len() {
            return false;
        }
        let mut result = true;
        while self.cx.is_empty() {
            if !self.fetch_next_x() {
                result = false;
                break;
            }
        }
        while self.cy.is_empty() {
            if !self.fetch_next_y() {
                result = false;
                break;
            }
        }
        result
    }

    fn fetch_next_x(&mut self) -> bool {
        self.x_it += 1;
        if let Some(&next) = self.x.get(self.x_it) {
            self.cx = next;
            true
        } else {
            false
        }
    }

    fn fetch_next_y(&mut self) -> bool {
        self.y_it += 1;
        if let Some(&next) = self.y.get(self.y_it) {
            self.cy = next;
            true
        } else {
            false
        }
    }

    fn update_event_offset(&mut self, event_type: IonEventType, length: u32) {
        self.front = Some(IonPairAlignEvent {
            event_type,
            x_iter: self.x_it,
            y_iter: self.y_it,
            length,
        });
    }

    fn yield_base_insertion(&mut self) {
        self.update_event_offset(
            IonEventType::BaseInsertion,
            u32::from(self.cy.len() - self.cx.len()),
        );
    }

    fn yield_base_deletion(&mut self) {
        self.update_event_offset(
            IonEventType::BaseDeletion,
            u32::from(self.cx.len() - self.cy.len()),
        );
    }

    fn yield_run_event(&mut self, event_type: IonEventType) {
        self.update_event_offset(event_type, 1);
    }

    fn yield_mismatch(&mut self) {
        self.yield_run_event(IonEventType::Mismatch);
    }

    fn yield_run_insertion(&mut self) {
        self.yield_run_event(IonEventType::RunInsertion);
    }

    fn yield_run_deletion(&mut self) {
        self.yield_run_event(IonEventType::RunDeletion);
    }

    fn finish_alignment_process(&mut self) {
        self.front = None;
        self.end_diff += (self.x.len() - self.x_it) as i32;
        self.end_diff -= (self.y.len() - self.y_it) as i32;
    }

    pub fn pop_front(&mut self) {
        debug_assert!(self.x_it <= self.x.len());
        debug_assert!(self.y_it <= self.y.len());

        loop {
            if !self.check_for_zero_length_runs() {
                if self.x_it == self.x.len()
                    && self.y_it != self.y.len()
                    && self.cy.len() < self.y[self.y_it].len()
                {
                    self.cx = self.x[self.x_it - 1];
                    self.cx.set_len(0);
                    self.yield_base_insertion();
                    self.fetch_next_y();
                    return;
                }
                if self.y_it == self.y.len()
                    && self.x_it != self.x.len()
                    && self.cx.len() < self.x[self.x_it].len()
                {
                    self.cy = self.y[self.y_it - 1];
                    self.cy.set_len(0);
                    self.yield_base_deletion();
                    self.fetch_next_x();
                    return;
                }
                self.finish_alignment_process();
                return;
            }

            let mut end = false;
            while self.cx.raw() == self.cy.raw() {
                // Both fetches contribute to the terminal run offset.
                end = !self.fetch_next_x();
                end |= !self.fetch_next_y();
                if end {
                    break;
                }
                self.at_the_start = false;
            }
            if end {
                continue;
            }

            if !self.check_for_zero_length_runs() {
                self.finish_alignment_process();
                return;
            }

            debug_assert!(!self.cx.is_empty() && !self.cy.is_empty());
            if self.cx.nucl() == self.cy.nucl() {
                self.at_the_start = false;
                if self.cx.len() >= 4 && self.cy.len() >= 4 {
                    if self.cx.len() < self.cy.len() {
                        self.yield_base_insertion();
                    } else {
                        self.yield_base_deletion();
                    }
                    self.fetch_next_x();
                    self.fetch_next_y();
                    return;
                }
                self.cx.set_len(self.cx.len() - 1);
                self.cy.set_len(self.cy.len() - 1);
                continue;
            }

            if self.at_the_start {
                self.cx.set_len(self.cx.len() - 1);
                self.cy.set_len(self.cy.len() - 1);
                self.yield_mismatch();
                return;
            }

            match get_hint(
                &self.x[self.x_it..],
                &self.y[self.y_it..],
                usize::from(self.cx.len()),
                usize::from(self.cy.len()),
            ) {
                Hint::Mismatch => {
                    self.cx.set_len(self.cx.len() - 1);
                    self.cy.set_len(self.cy.len() - 1);
                    self.yield_mismatch();
                }
                Hint::Insertion => {
                    self.cy.set_len(self.cy.len() - 1);
                    self.yield_run_insertion();
                }
                Hint::Deletion => {
                    self.cx.set_len(self.cx.len() - 1);
                    self.yield_run_deletion();
                }
            }
            return;
        }
    }
}

pub fn distance_hkmer(
    x: &[HomopolymerRun],
    y: &[HomopolymerRun],
    tau: u32,
    end_diff: Option<&mut i32>,
) -> u32 {
    distance_hkmer_with_costs::<1, 1, 1, 1, 1>(x, y, tau, end_diff)
}

/// The optional end difference is the signed count of unmatched trailing runs.
pub fn distance_hkmer_with_costs<
    const MISMATCH_COST: i32,
    const BASE_INSERTION_COST: i32,
    const RUN_INSERTION_COST: i32,
    const BASE_DELETION_COST: i32,
    const RUN_DELETION_COST: i32,
>(
    x: &[HomopolymerRun],
    y: &[HomopolymerRun],
    tau: u32,
    end_diff: Option<&mut i32>,
) -> u32 {
    let mut distance = 0_u32;
    let mut aligner = IonPairAligner::new(x, y);
    while !aligner.empty() {
        let event = aligner.front();
        let cost = match event.event_type {
            IonEventType::Mismatch => MISMATCH_COST,
            IonEventType::BaseInsertion => BASE_INSERTION_COST,
            IonEventType::RunInsertion => RUN_INSERTION_COST,
            IonEventType::BaseDeletion => BASE_DELETION_COST,
            IonEventType::RunDeletion => RUN_DELETION_COST,
        };
        distance = distance.wrapping_add((cost as u32).wrapping_mul(event.length));
        if distance > tau && end_diff.is_none() {
            break;
        }
        aligner.pop_front();
    }
    if let Some(end_diff) = end_diff {
        *end_diff = aligner.end_diff();
    }
    distance
}
