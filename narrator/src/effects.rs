// The cue follows its original round through the playback queue and console previews.
use chimera::{
    control::score::{ControlKey, Gesture, Targets},
    phonetics::{Plan, planner::is_vowel},
};

const RATE: f32 = 48_000.0;

pub fn amount(cue: &str) -> f32 {
    const SUPERVISOR: [&str; 16] = [
        "control",
        "fair_play",
        "specificity",
        "undecidable",
        "shape",
        "destruction",
        "symbols",
        "will",
        "being",
        "contradiction",
        "illumine",
        "redeemer",
        "free_will",
        "particles",
        "shadow",
        "captain",
    ];
    if let Some(i) = SUPERVISOR.iter().position(|&key| key == cue) {
        return 0.12 + i as f32 * 0.05;
    }
    match cue {
        "beyond" => 0.04,
        "both" => 0.055,
        "nothing" => 0.07,
        "reason" => 0.095,
        "boss_opening" => 0.92,
        "shift" | "quadrature" | "symmetry" | "horizon" | "surreal" | "lagrangian" => 0.95,
        "rise" => 1.0,
        _ => 0.0,
    }
}

pub fn bend_vowels(plan: &mut Plan, amount: f32, pitch: f64) {
    // Unequal intervals relative to the existing inflection, in cents.
    let bends = [(655., 347.), (-149., 748.), (1051., 146.), (251., -353.)];
    let mut gestures = Vec::new();
    for (i, v) in plan
        .segments
        .iter()
        .filter(|v| is_vowel(&v.ipa, "male".into()) && v.t1 - v.t0 >= 0.075)
        .enumerate()
    {
        let base = plan
            .gestures
            .iter()
            .rev()
            .filter(|g| g.t0 <= v.t0 + 0.001 && g.t1 >= v.t0)
            .find_map(|g| g.targets.get(ControlKey::F0))
            .unwrap_or(pitch);
        let (first, second) = bends[i % bends.len()];
        let length = v.t1 - v.t0;
        for (start, end, cents) in [(0.08, 0.53, first), (0.54, 0.98, second)] {
            let hz = base * 2.0_f64.powf(cents * f64::from(amount) / 1200.0);
            gestures.push(Gesture::new(
                v.t0 + start * length,
                v.t0 + end * length,
                0.017,
                0.012,
                22.0,
                Targets::default().with(ControlKey::F0, hz),
            ));
        }
    }
    plan.gestures.extend(gestures);
}

fn decay_seconds(amount: f32) -> f32 {
    0.17 + 0.98 * amount
}

pub fn tail_frames(amount: f32) -> usize {
    (RATE * decay_seconds(amount) * 1.2).ceil() as usize
}

// Integral of the asymmetric clip curve. Averaging the curve across each input
// step reduces the aliasing that a hard clip adds to consonants.
fn clip_integral(x: f32) -> f32 {
    let clipped = x.clamp(-0.72, 1.0);
    clipped * (x - 0.5 * clipped)
}

pub fn process(pcm: &mut [f32], spoken: usize, amount: f32, peak_limit: f32) {
    let drive = 1.0 + 21.0 * amount * amount;
    let mix = 0.94 * amount;
    let mut previous = 0.0;
    let mut dc = 0.0;
    let mut wet = Vec::with_capacity(spoken);
    let mut dry_energy = 0.0;
    let mut wet_energy = 0.0;
    for &sample in &pcm[..spoken] {
        let input = sample * drive;
        let delta = input - previous;
        let clipped = if delta.abs() < 0.0001 {
            input.clamp(-0.72, 1.0)
        } else {
            (clip_integral(input) - clip_integral(previous)) / delta
        };
        previous = input;
        dc += 0.007 * (clipped - dc);
        let value = clipped - dc;
        wet.push(value);
        wet_energy += value * value;
        dry_energy += sample * sample;
    }
    let makeup = (dry_energy / wet_energy.max(1e-12)).sqrt();
    for (dry, wet) in pcm.iter_mut().zip(wet) {
        *dry = *dry * (1.0 - mix) + wet * makeup * mix;
    }
    pcm[spoken..].fill(0.0);

    // Four differently spaced, damped reflections feed two short all-pass
    // diffusers. Keep the return mono so the game can position the Golem.
    let mut room = vec![0.0; pcm.len()];
    for delay in [1499, 1601, 1867, 2099] {
        let feedback = 0.001_f32.powf(delay as f32 / (RATE * decay_seconds(amount)));
        let mut history = vec![0.0; delay];
        let mut damped = 0.0;
        for (i, (&dry, echo)) in pcm.iter().zip(&mut room).enumerate() {
            let tap = &mut history[i % delay];
            damped += 0.38 * (*tap - damped);
            *echo += damped * 0.25;
            *tap = dry + damped * feedback;
        }
    }
    for delay in [373, 211] {
        let mut history = vec![0.0; delay];
        for (i, sample) in room.iter_mut().enumerate() {
            let tap = &mut history[i % delay];
            let output = *tap - 0.56 * *sample;
            *tap = *sample + 0.56 * output;
            *sample = output;
        }
    }
    for (sample, echo) in pcm.iter_mut().zip(room) {
        *sample += echo * amount * 1.15;
    }
    let peak = pcm.iter().fold(peak_limit, |max, &x| max.max(x.abs()));
    for sample in pcm {
        *sample *= peak_limit / peak;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn intensity_follows_round_order_and_holds_across_boss_loops() {
        let cues = "question beyond both nothing reason control fair_play specificity undecidable shape destruction symbols will being contradiction illumine redeemer free_will particles shadow captain boss_opening shift rise";
        let levels: Vec<_> = cues.split_whitespace().map(amount).collect();
        assert!(levels.windows(2).all(|w| w[0] < w[1]));
        assert_eq!(amount("question"), 0.0);
        assert_eq!(amount("multi_kill"), 0.0);
        assert_eq!(amount("lagrangian"), amount("shift"));
    }
}
