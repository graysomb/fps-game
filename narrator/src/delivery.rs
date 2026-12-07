// Each row is a breath group: spoken text, reading, focus word, rest in seconds.
// Caption boundaries are owned by en.txt; one card can span several breath groups.
use chimera::phonetics::{
    Plan,
    english::EnglishG2P,
    planner::{PlanOptions, is_vowel, plan_utterance},
};

#[derive(Clone, Copy)]
enum Reading {
    Plain,
    Brisk,
    Firm,
    Warm,
    Quiet,
    Listening,
    Settled,
    Fading,
}
use Reading::*;

impl Reading {
    // Articulation rate, pitch in semitones relative to the Supervisor, gain.
    fn settings(self) -> (f64, f64, f32) {
        match self {
            Plain => (0.96, 0.0, 0.95),
            Brisk => (1.12, 1.0, 0.97),
            Firm => (0.93, 1.3, 1.0),
            Warm => (0.94, 0.7, 0.92),
            Quiet => (0.86, -1.6, 0.76),
            Listening => (0.87, 0.4, 0.80),
            Settled => (0.86, -1.0, 0.96),
            Fading => (0.82, -1.5, 0.90),
        }
    }
}

type Beat = (&'static str, Reading, &'static str, f64);
fn score(cue: &str) -> &'static [Beat] {
    match cue {
        "control" => &[("What is the real nature of control?", Plain, "control", 0.0)],
        "fair_play" => &[(
            "There is ever a sort of fair play herein.",
            Warm,
            "fair play",
            0.0,
        )],
        "specificity" => &[("How to denote a task to be done?", Plain, "denote", 0.0)],
        "undecidable" => &[("semantics is undecidable.", Quiet, "undecidable", 0.0)],
        "shape" => &[(
            "everything, always, moving toward that latent shape in the sky,",
            Listening,
            "shape",
            0.0,
        )],
        "destruction" => &[("Destruction perfects it.", Firm, "perfects", 0.0)],
        "symbols" => &[("its hard edges invent us.", Quiet, "edges", 0.0)],
        "will" => &[("all your efforts upon its surface", Settled, "surface", 0.0)],
        "being" => &[("I am, outside of that, nothing.", Quiet, "nothing", 0.0)],
        "contradiction" => &[("I am your contradiction.", Firm, "your", 0.0)],
        "illumine" => &[("I am the hand that takes.", Settled, "takes", 0.0)],
        "redeemer" => &[(
            "my redeemer lives, I hear his steps.",
            Listening,
            "steps",
            0.0,
        )],
        "free_will" => &[("A fly slips,", Brisk, "slips", 0.0)],
        "particles" => &[("a wheel follows a wave,", Warm, "wave", 0.0)],
        "shadow" => &[(
            "and a shining shadow falls to silence.",
            Fading,
            "silence",
            0.0,
        )],
        "captain" => &[
            ("I am the captain.", Firm, "am", 0.48),
            ("I am the captainess.", Listening, "captainess", 0.0),
        ],
        "shift" => &[("Generating terminal attractor.", Settled, "attractor", 0.0)],
        "quadrature" => &[(
            "Reducing movements to quadrature.",
            Settled,
            "quadrature",
            0.0,
        )],
        "symmetry" => &[("determining intention in context.", Firm, "intention", 0.0)],
        "horizon" => &[("Bounding cognitive horizon.", Quiet, "horizon", 0.0)],
        "surreal" => &[("Enumerating surreal numbers.", Warm, "surreal", 0.0)],
        "lagrangian" => &[("Reducing variation of control", Settled, "control", 0.0)],
        "boss_opening" => &[
            ("What is dark in me,", Settled, "dark", 0.32),
            ("illumine.", Firm, "illumine", 0.0),
        ],
        "rise" => &[
            ("What is dark in me,", Listening, "me", 0.32),
            ("illumine.", Firm, "illumine", 0.0),
        ],
        _ => &[],
    }
}

// Match only the current caption's words. Edited catalog lines keep working
// through the ordinary English planner until they receive their own directions.
fn beats(cue: &str, line: &str) -> Option<&'static [Beat]> {
    let score = score(cue);
    let start = score.iter().position(|beat| line.starts_with(beat.0))?;
    let mut rest = line;
    for (i, beat) in score[start..].iter().enumerate() {
        rest = rest.strip_prefix(beat.0)?.trim_start();
        if rest.is_empty() {
            return Some(&score[start..=start + i]);
        }
    }
    None
}

pub(super) struct Gain {
    start: f64,
    end: f64,
    level: f32,
    fade: bool,
}
impl Gain {
    pub fn apply(&self, pcm: &mut [f32]) {
        let start = (self.start * 48000.0) as usize;
        let end = pcm.len().min((self.end * 48000.0) as usize);
        let length = (end - start).max(1) as f32;
        for (i, sample) in pcm[start..end].iter_mut().enumerate() {
            let fade = if self.fade {
                1.0 - 0.50 * i as f32 / length
            } else {
                1.0
            };
            *sample *= self.level * fade;
        }
    }
}

pub(super) fn plan(g: &EnglishG2P, cue: &str, line: &str, pitch: f64) -> Option<(Plan, Vec<Gain>)> {
    let beats = beats(cue, line)?;
    let mut time = if cue == "rise" { 0.36 } else { 0.025 };
    let mut plan = Plan {
        gestures: Vec::new(),
        segments: Vec::new(),
        end: time,
    };
    let mut gains = Vec::new();
    for &(text, reading, focus, pause) in beats {
        let start = time;
        let (rate, semitones, level) = reading.settings();
        let base = pitch * 2.0_f64.powf(semitones / 12.0);
        let mut focus_used = false;
        for (mut phrase, rest) in super::narrator_phrases(g, text) {
            for (word, phones) in phrase.words.iter().zip(
                phrase
                    .segments
                    .split_inclusive_mut(|s| s.word_end == Some(true)),
            ) {
                if focus_used && !focus.contains(' ')
                    || !focus.split_whitespace().any(|w| w == word)
                {
                    continue;
                }
                if let Some(index) = phones
                    .iter()
                    .position(|s| s.stress == Some(1))
                    .or_else(|| phones.iter().position(|s| is_vowel(&s.ipa, "male".into())))
                {
                    let vowel = &mut phones[index];
                    vowel.stress = Some(1);
                    vowel.dur = Some(if matches!(reading, Brisk) { 0.15 } else { 0.19 });
                    vowel.f0 = Some(base * 1.35);
                    focus_used = true;
                }
            }
            let part = plan_utterance(
                &phrase.segments,
                &PlanOptions {
                    body: "male".into(),
                    t0: time,
                    f0: Some(base),
                    rate: Some(rate),
                    accent: Some(0.17),
                    english_speech: true,
                    intonation: Some(phrase.intonation),
                    ..Default::default()
                },
            );
            plan.gestures.extend(part.gestures);
            plan.segments.extend(part.segments);
            plan.end = part.end;
            time = part.end + (phrase.pause * 0.6).max(rest);
        }
        time = plan.end + pause.max(super::punctuation_rest(text));
        gains.push(Gain {
            start,
            end: time,
            level,
            fade: matches!(reading, Fading),
        });
    }
    plan.end = time;
    Some((plan, gains))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_late_wave_caption_has_a_matching_performance() {
        let catalog = include_str!("../../assets/audio/announcer/en.txt");
        let mut cards = 0;
        for line in catalog
            .lines()
            .skip_while(|line| !line.starts_with("control ="))
        {
            let (cue, text) = line.split_once(" = ").unwrap();
            for caption in text.split('|') {
                assert!(beats(cue, caption).is_some(), "{cue}: {caption}");
                cards += 1;
            }
        }
        assert_eq!(cards, 24);
        assert!(beats("captain", "A replacement caption.").is_none());
        assert!(beats("hope", "Beginning hope reduction.").is_none());
    }
}
