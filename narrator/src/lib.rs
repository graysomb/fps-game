// Native adapter for CHIMERA's English speech planner. The game owns the PCM buffer.
use chimera::{
    anatomy::human::BODY_MALE,
    phonetics::{
        english::EnglishG2P,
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
    if line.is_empty() || line.len() > 512 {
        return None;
    }
    let dict = fs::File::open(dir.join("cmudict.txt.gz")).ok()?;
    let mut text = String::new();
    flate2::read::GzDecoder::new(dict)
        .read_to_string(&mut text)
        .ok()?;
    let mut g = EnglishG2P::new();
    g.load_dict(&text);
    let mut consonant_accents = Vec::new();
    let phrases: Vec<_> = g
        .to_phrases(&line.replace('-', " "))
        .into_iter()
        .map(|mut p| {
            // Shape the onset of the named word, preserving other words'
            // consonants when the author edits the line.
            for (word, phones) in p.words.iter().zip(
                p.segments
                    .split_inclusive_mut(|phone| phone.word_end == Some(true)),
            ) {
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
            PhraseInput {
                segments: p.segments,
                intonation: Some(p.intonation),
                pause: Some(p.pause),
            }
        })
        .collect();
    let pitch = 74.0;
    let plan = plan_phrases(
        &phrases,
        &PlanOptions {
            body: "male".into(),
            t0: 0.025,
            f0: Some(pitch),
            rate: Some(0.95),
            accent: Some(0.36),
            english_speech: true,
            ..Default::default()
        },
    );
    let n = ((plan.end + 0.16) * 48000.0).ceil() as usize;
    let pcm = samples.get_mut(..n)?;
    let mut voice = HumanVoice::new(48000.0, BODY_MALE, 2);
    voice.set_source(&SourcePatch::f0(pitch));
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
    for x in pcm {
        *x *= 0.82 / peak;
    }
    Some(n)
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
