// Native adapter for CHIMERA's English speech planner. The game owns the PCM buffer.
mod delivery;
mod effects;
use chimera::{
    anatomy::human::BODY_MALE,
    control::score::{ControlKey, Gesture, Targets},
    phonetics::{
        english::{EnglishG2P, Phrase},
        planner::{PhraseInput, PlanOptions, plan_phrases},
    },
    voice::human_voice::{HumanVoice, SourcePatch},
};
use std::{
    ffi::{CStr, c_char},
    fs,
    io::Read,
    path::Path,
};

fn render(dir: &Path, cue: &str, samples: &mut [f32]) -> Option<usize> {
    let catalog = fs::read_to_string(dir.join("en.txt")).ok()?;
    let line = catalog
        .lines()
        .filter_map(|s| s.split_once('='))
        .find(|(key, _)| key.trim() == cue)?
        .1
        .trim();
    synthesize(dir, line, 0, cue, samples)
}

fn synthesize(
    dir: &Path,
    line: &str,
    pitch_step: u8,
    cue: &str,
    samples: &mut [f32],
) -> Option<usize> {
    if pitch_step > 2 || line.is_empty() || line.len() > 512 {
        return None;
    }
    let dict = fs::File::open(dir.join("cmudict.txt.gz")).ok()?;
    let mut text = String::new();
    flate2::read::GzDecoder::new(dict)
        .read_to_string(&mut text)
        .ok()?;
    let mut g = EnglishG2P::new();
    g.load_dict(&text);
    let pitch = 74.0 * 2.0_f64.powf(f64::from(pitch_step) / 6.0);
    // Cue identity travels with the queued text, including when the next wave
    // starts before a closing passage finishes or the console previews it early.
    let intimacy = match cue {
        "hope_detected" | "hope" | "hope_failed" | "graces" => 0.45,
        "grace" | "grace_failed" | "question" | "beyond" | "both" | "nothing" | "reason"
        | "control" | "fair_play" | "specificity" | "undecidable" => 1.0,
        "shape" | "destruction" | "symbols" | "will" | "being" | "contradiction" | "illumine"
        | "redeemer" | "free_will" | "captain" | "particles" | "shadow" | "boss_opening" => 1.4,
        "rise" => 1.8,
        _ => 0.0,
    };
    let mut consonant_accents = Vec::new();
    let (mut plan, gains) = if let Some(directed) = delivery::plan(&g, cue, line, pitch) {
        directed
    } else {
        (
            catalog_plan(&g, line, cue, pitch, intimacy, &mut consonant_accents),
            Vec::new(),
        )
    };
    let effect = effects::amount(cue);
    if effect > 0.0 && !matches!(cue, "beyond" | "both" | "nothing" | "reason") {
        effects::bend_vowels(&mut plan, effect, pitch);
    }
    if cue == "rise" {
        let inhale = Targets::default()
            .with(ControlKey::BREATH, -0.64)
            .with(ControlKey::ABDUCTION, 0.32);
        plan.gestures
            .push(Gesture::new(0.02, 0.22, 0.055, 0.065, 3.0, inhale));
    }
    let n = ((plan.end + 0.16) * 48000.0).ceil() as usize;
    let pcm = samples.get_mut(..n)?;
    let mut voice = HumanVoice::new(48000.0, BODY_MALE, 2);
    voice.set_source(&SourcePatch {
        f0: Some(pitch),
        breathiness: Some(0.15 + 0.10 * intimacy),
        tension: Some(0.50 - 0.06 * intimacy),
        drift: Some(5.0 + 2.0 * intimacy),
        ..Default::default()
    });
    voice.schedule(&plan.gestures);
    for block in pcm.chunks_mut(128) {
        voice.render(block);
    }
    // Use the planner's clock so accents follow changes in word order and timing.
    let consonants = plan
        .segments
        .iter()
        .filter(|s| matches!(s.ipa.as_str(), "m" | "k"));
    for (segment, accent) in consonants.zip(consonant_accents) {
        if !accent {
            continue;
        }
        let (start, end, gain) = if segment.ipa == "m" {
            (segment.t0, segment.t1, 2.1)
        } else {
            // The audible burst and aspiration straddle the end of the closure.
            (segment.t1 - 0.025, segment.t1 + 0.080, 2.5)
        };
        let first = (start * 48000.0) as usize;
        let last = pcm.len().min((end * 48000.0) as usize);
        for i in first..last {
            let fade = ((i - first).min(last - 1 - i) as f32 / 480.0).min(1.0);
            pcm[i] *= 1.0 + fade * (gain - 1.0);
        }
    }
    if !pcm.iter().all(|x| x.is_finite()) {
        return None;
    }
    let peak = pcm.iter().fold(0.0f32, |p, x| p.max(x.abs()));
    if peak < 0.0001 {
        return None;
    }
    let target_peak = if cue == "rise" { 0.52 } else { 0.82 };
    for x in pcm.iter_mut() {
        *x *= target_peak / peak;
    }
    for gain in gains {
        gain.apply(pcm);
    }
    Some(apply_effect(samples, n, effect, target_peak))
}

fn apply_effect(samples: &mut [f32], spoken: usize, effect: f32, peak: f32) -> usize {
    if effect <= 0.0 {
        return spoken;
    }
    let frames = (spoken + effects::tail_frames(effect)).min(samples.len());
    effects::process(&mut samples[..frames], spoken, effect, peak);
    frames
}

/// Adds a campaign cue's distortion, chorus and reverb to a cached dry callout.
/// # Safety
/// cue must be terminated UTF-8 and pcm must hold capacity writable floats.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn fps_narrator_apply_story_effects(
    cue: *const c_char,
    pcm: *mut f32,
    spoken: usize,
    capacity: usize,
) -> usize {
    if cue.is_null() || pcm.is_null() || spoken == 0 || spoken > capacity {
        return 0;
    }
    std::panic::catch_unwind(|| {
        let Ok(key) = (unsafe { CStr::from_ptr(cue) }).to_str() else {
            return 0;
        };
        let samples = unsafe { std::slice::from_raw_parts_mut(pcm, capacity) };
        apply_effect(samples, spoken, effects::amount(key), 0.82)
    })
    .unwrap_or(0)
}

fn punctuation_rest(text: &str) -> f64 {
    match text.trim_end().as_bytes().last() {
        Some(b',') => 0.45,
        Some(b'.') => 0.80,
        _ => 0.0,
    }
}

// Keep the written delimiter alongside CHIMERA's phrase. Its default pause
// alone cannot distinguish a period from a question or exclamation mark.
fn narrator_phrases(g: &EnglishG2P, text: &str) -> Vec<(Phrase, f64)> {
    let mut result = Vec::new();
    for clause in text.split_inclusive([',', '.']) {
        let mut phrases = g.to_phrases(&clause.replace('-', " ").replace('—', ", "));
        let last = phrases.len().saturating_sub(1);
        for (i, phrase) in phrases.drain(..).enumerate() {
            result.push((
                phrase,
                if i == last {
                    punctuation_rest(clause)
                } else {
                    0.0
                },
            ));
        }
    }
    result
}

fn catalog_plan(
    g: &EnglishG2P,
    line: &str,
    cue: &str,
    pitch: f64,
    intimacy: f64,
    consonant_accents: &mut Vec<bool>,
) -> chimera::phonetics::Plan {
    let mut stressed_that = false;
    let phrases: Vec<_> = narrator_phrases(g, line)
        .into_iter()
        .map(|(mut p, rest)| {
            // Shape the onset of the named word, preserving other words'
            // consonants when the author edits the line.
            for (word, phones) in p.words.iter().zip(
                p.segments
                    .split_inclusive_mut(|phone| phone.word_end == Some(true)),
            ) {
                let stress = match (cue, word.as_str()) {
                    ("being" | "legacy_being", "that") if !stressed_that => {
                        stressed_that = true;
                        Some((1.35, 0.22))
                    }
                    ("being" | "legacy_being", "nothing") => Some((1.35, 0.22)),
                    ("question", "you") => Some((1.38, 0.17)),
                    ("question", "end") => Some((0.94, 0.21)),
                    ("both", "both") => Some((1.28, 0.22)),
                    ("both", "us") => Some((0.98, 0.19)),
                    ("captain", "captainess") => Some((1.16, 0.24)),
                    ("shadow", "silence") | ("rise", "dark") => Some((1.08, 0.20)),
                    _ => None,
                };
                if let Some((ratio, duration)) = stress {
                    if let Some(vowel) = phones.iter_mut().find(|p| p.stress.is_some()) {
                        vowel.stress = Some(1);
                        vowel.f0 = Some(pitch * ratio);
                        vowel.dur = Some(duration);
                    }
                }
                let onset = &mut phones[0];
                match (word.as_str(), onset.ipa.as_str()) {
                    ("multi", "m") => onset.dur = Some(0.22),
                    ("kill", "k") => {
                        onset.dur = Some(0.125);
                        onset.aspirated = Some(true);
                        onset.vot = Some(0.080);
                    }
                    _ => {}
                }
                for (i, phone) in phones.iter().enumerate() {
                    if matches!(phone.ipa.as_str(), "m" | "k") {
                        consonant_accents.push(
                            i == 0
                                && matches!(
                                    (word.as_str(), phone.ipa.as_str()),
                                    ("multi", "m") | ("kill", "k")
                                ),
                        );
                    }
                }
            }
            let pause = match (cue, p.words.last().map(String::as_str)) {
                ("hope_detected", Some("detected")) => 0.67,
                ("captain", Some("captain")) => 0.58,
                _ if intimacy >= 1.4 && p.words.len() > 4 => p.pause + 0.09,
                _ => p.pause,
            };
            PhraseInput {
                segments: p.segments,
                intonation: Some(p.intonation),
                pause: Some(pause.max(rest)),
            }
        })
        .collect();
    let mut plan = plan_phrases(
        &phrases,
        &PlanOptions {
            body: "male".into(),
            t0: if cue == "rise" { 0.36 } else { 0.025 },
            f0: Some(pitch),
            rate: Some(0.95 - 0.04 * intimacy),
            accent: Some(if intimacy == 1.4 { 0.40 } else { 0.36 }),
            english_speech: true,
            ..Default::default()
        },
    );
    plan.end += punctuation_rest(line);
    plan
}

/// Renders 48 kHz mono float PCM. Returns zero on failure.
/// # Safety
/// dir must be a terminated UTF-8 string and out writable for capacity samples.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn fps_narrator_render(
    dir: *const c_char,
    out: *mut f32,
    capacity: usize,
) -> usize {
    unsafe { fps_narrator_render_cue(dir, c"multi_kill".as_ptr(), out, capacity) }
}

/// Renders a named catalog entry as 48 kHz mono float PCM.
/// # Safety
/// dir and cue must be terminated UTF-8 strings and out writable for capacity samples.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn fps_narrator_render_cue(
    dir: *const c_char,
    cue: *const c_char,
    out: *mut f32,
    capacity: usize,
) -> usize {
    if cue.is_null() || dir.is_null() || out.is_null() {
        return 0;
    }
    std::panic::catch_unwind(|| {
        let path = unsafe { CStr::from_ptr(dir) }.to_str().ok()?;
        let cue = unsafe { CStr::from_ptr(cue) }.to_str().ok()?;
        render(Path::new(path), cue, unsafe {
            std::slice::from_raw_parts_mut(out, capacity)
        })
    })
    .ok()
    .flatten()
    .unwrap_or(0)
}

/// Render one caption-sized story segment, at the requested escalation level.
/// # Safety
/// dir and text must be terminated UTF-8; out must hold capacity floats.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn fps_narrator_render_line(
    dir: *const c_char,
    text: *const c_char,
    level: u8,
    emphasize_being: u8,
    out: *mut f32,
    capacity: usize,
) -> usize {
    if dir.is_null() || text.is_null() || out.is_null() {
        return 0;
    }
    std::panic::catch_unwind(|| {
        let path = unsafe { CStr::from_ptr(dir) }.to_str().ok()?;
        let line = unsafe { CStr::from_ptr(text) }.to_str().ok()?;
        synthesize(
            Path::new(path),
            line,
            level,
            if emphasize_being != 0 {
                "legacy_being"
            } else {
                ""
            },
            unsafe { std::slice::from_raw_parts_mut(out, capacity) },
        )
    })
    .ok()
    .flatten()
    .unwrap_or(0)
}

/// Render a campaign segment with the delivery associated with its catalog key.
/// # Safety
/// dir, cue and text must be terminated UTF-8; out must hold capacity floats.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn fps_narrator_render_story(
    dir: *const c_char,
    cue: *const c_char,
    text: *const c_char,
    level: u8,
    out: *mut f32,
    capacity: usize,
) -> usize {
    if dir.is_null() || cue.is_null() || text.is_null() || out.is_null() {
        return 0;
    }
    std::panic::catch_unwind(|| {
        let path = unsafe { CStr::from_ptr(dir) }.to_str().ok()?;
        let key = unsafe { CStr::from_ptr(cue) }.to_str().ok()?;
        let line = unsafe { CStr::from_ptr(text) }.to_str().ok()?;
        synthesize(Path::new(path), line, level, key, unsafe {
            std::slice::from_raw_parts_mut(out, capacity)
        })
    })
    .ok()
    .flatten()
    .unwrap_or(0)
}
