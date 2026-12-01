// SPDX-License-Identifier: GPL-2.0-or-later
//! Selective comparisons of caller-paired, decoded recordings.
//!
//! This interface is separate from the streaming single-recording analyzer.
//! It borrows PCM for the duration of a call and never retains it in a report.
mod align;
mod energy;
mod tonal;

use crate::{Error, Format, Outcome, Settings};
use std::cmp::Ordering;

/// One comparison measurement. Existing single-recording selections are unchanged.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub enum Measurement {
    /// Residual-to-reference energy after alignment and a common scalar gain.
    NullDepth,
    /// Loudness-matched spectral power difference.
    TonalBalance,
    /// Relative playback speed and pitch-equivalent cents.
    Speed,
    /// Global polarity and stereo channel order.
    PolarityAndChannels,
    /// Exact decoded identity; retained statistics also support explicit null policy.
    SameAudio,
    /// Album-relative change in integrated track loudness.
    TrackLevels,
    /// Peak local speed departure from the affine clock fit.
    TimingDrift,
    /// Statistics of aligned rolling residual-to-reference energy.
    ResidualOverTime,
}

impl Measurement {
    /// All eight comparison measurements, in specification order.
    pub const ALL: [Self; 8] = [
        Self::NullDepth,
        Self::TonalBalance,
        Self::Speed,
        Self::PolarityAndChannels,
        Self::SameAudio,
        Self::TrackLevels,
        Self::TimingDrift,
        Self::ResidualOverTime,
    ];
}

/// An independent comparison selection; the default is empty.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub struct Measurements(u8);

impl Measurements {
    /// Request all comparison measurements.
    pub const fn all() -> Self {
        Self(u8::MAX)
    }
    /// Select individual measurements. Duplicate entries are harmless.
    pub fn new(items: &[Measurement]) -> Self {
        Self(items.iter().fold(0, |mask, item| mask | (1 << *item as u8)))
    }
    /// Whether a measurement was requested.
    pub const fn contains(self, item: Measurement) -> bool {
        self.0 & (1 << item as u8) != 0
    }
    /// Persistable selection mask.
    pub const fn bits(self) -> u8 {
        self.0
    }
    /// Recover a selection mask. All eight bits are defined.
    pub const fn from_bits(bits: u8) -> Self {
        Self(bits)
    }
    fn any(self, items: &[Measurement]) -> bool {
        items.iter().any(|&m| self.contains(m))
    }
}

/// One decoded recording. Samples are interleaved in the format's channel order.
#[derive(Clone, Copy, Debug)]
pub struct Recording<'a> {
    /// Original decoded format.
    pub format: &'a Format,
    /// Normalized finite binary64 PCM, using the ordinary analyzer's conventions.
    pub samples: &'a [f64],
}

impl Recording<'_> {
    fn frames(self) -> usize {
        self.samples.len() / self.format.channels
    }
    fn sample(self, frame: usize, channel: usize) -> f64 {
        self.samples[frame * self.format.channels + channel]
    }
    fn validate(self) -> Result<(), Error> {
        crate::stream::validate_format(self.format, Settings::default())?;
        crate::stream::validate_samples(self.format, self.samples)?;
        if self.frames() == 0 {
            return Err(Error::Empty);
        }
        if self.frames() as u64 > crate::stream::MAX_FRAMES {
            return Err(Error::ResourceLimit);
        }
        Ok(())
    }
}

/// Provenance of reference A, asserted by the caller rather than inferred from PCM.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub enum ReferenceSource {
    /// Digital timebase appropriate for relative drift measurement.
    Digital,
    /// Analog timebase or unknown provenance; no drift claim is made.
    AnalogOrUnknown,
}

/// Caller-selected track pair. A is the reference, B the recording under test.
#[derive(Clone, Copy, Debug)]
pub struct Pair<'a> {
    /// Reference recording A.
    pub reference: Recording<'a>,
    /// Recording B.
    pub recording: Recording<'a>,
    /// Provenance of A for timing drift.
    pub reference_source: ReferenceSource,
}

impl Pair<'_> {
    fn validate(self) -> Result<(), Error> {
        if self.reference.format.sample_rate != self.recording.format.sample_rate {
            return Err(Error::Configuration(
                "comparison sample rates differ; caller must convert",
            ));
        }
        self.reference.validate()?;
        self.recording.validate()?;
        Ok(())
    }
}

/// Original decoded duration comparison, independent of selected measurements.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub struct Duration {
    /// Sample rate in Hz.
    pub sample_rate: u32,
    /// Frames in A.
    pub reference_frames: u64,
    /// Frames in B.
    pub recording_frames: u64,
}
impl Duration {
    /// True only for exactly equal decoded durations (not merely aligned overlap).
    pub const fn agrees(self) -> bool {
        self.reference_frames == self.recording_frames
    }
}

/// Speed of B relative to A. Positive means faster playback / shorter duration.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub struct Speed {
    /// Relative playback speed in percent (zero means equal speed).
    pub percent: f64,
    /// Pitch-equivalent cents (not a pitch measurement).
    pub cents: f64,
    /// Empirical fit scatter expressed in percentage points, not a confidence interval.
    pub fit_scatter_percent: f64,
}

/// Global polarity and stereo channel mapping of B relative to A.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub enum PolarityAndChannels {
    /// Same channel order and polarity.
    Same,
    /// All channels inverted.
    Inverted,
    /// Left and right exchanged.
    Swapped,
    /// Left and right exchanged and all channels inverted.
    SwappedAndInverted,
    /// Album only: distinguishable track results disagree.
    Mixed,
}

/// Native identity or caller-policy aligned equivalence. The exact APIs never
/// emit `SameWithinNull`.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub enum SameAudio {
    /// Identical binary64 bit patterns in order (including signed zeros).
    Same,
    /// Positive gain-only match, exact or within the explicit null policy.
    SameAfterGain {
        /// Linear amplitude gain from A to B (exact ratio or fitted reciprocal).
        gain: f64,
    },
    /// Neither applicable identity/equivalence test passed.
    Different,
    /// Aligned null passes the caller's threshold and unity-gain tolerance.
    /// This is NOT a statement of bit identity.
    SameWithinNull,
}

/// Caller-selected equivalence criteria. No default threshold is implied.
/// Alignment uses the existing affine clock and overlap admission. Polarity
/// inversion and channel exchange are not positive gain-only equivalence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SameAudioPolicy {
    maximum_null_db: f64,
    unity_gain_tolerance_db: f64,
}
impl SameAudioPolicy {
    /// A null at or below `maximum_null_db` qualifies; a fitted gain within
    /// `unity_gain_tolerance_db` of 0 dB is reported as same, not bit-identical.
    pub fn new(maximum_null_db: f64, unity_gain_tolerance_db: f64) -> Result<Self, Error> {
        if !maximum_null_db.is_finite() || maximum_null_db >= 0.0
            || !unity_gain_tolerance_db.is_finite() || unity_gain_tolerance_db < 0.0 {
            return Err(Error::Configuration("invalid same-audio null/gain policy"));
        }
        Ok(Self { maximum_null_db, unity_gain_tolerance_db })
    }
}

/// Album same-audio count. Gain-only matches are included separately.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub struct SameAudioCount {
    /// Bit-identical and (in policy mode) unity-gain aligned matches.
    pub same: usize,
    /// Additional positive gain-only pairs.
    pub same_after_gain: usize,
    /// Number of supplied pairs.
    pub total: usize,
}

/// Rolling null-depth summary in dB relative to A's energy in each window.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub struct ResidualSummary {
    /// Median (lower empirical quantile).
    pub median_db: f64,
    /// 99th percentile (nearest rank).
    pub percentile_99_db: f64,
    /// Largest residual ratio.
    pub worst_db: f64,
    /// Number of informative windows.
    pub windows: usize,
}

/// One spectral difference bin. Positive means more energy in B after matching.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub struct TonalBin {
    /// Frequency in Hz.
    pub frequency_hz: f64,
    /// Signed difference in dB; unobservable bins carry an explicit reason.
    pub difference_db: Outcome<f64>,
}

/// Loudness normalization used by the tonal comparison.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub enum TonalNormalization {
    /// Integrated native BS.1770 loudness.
    IntegratedLoudness,
    /// Channel-mean broadband energy fallback when integrated loudness is unavailable.
    BroadbandRms,
    /// One or both recordings have no usable power; no loudness match exists.
    Unavailable,
}

/// A numerical full-resolution spectral difference curve and its strongest material bin.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub struct TonalBalance {
    /// Gain added to B in dB to match A, or explicit unavailability.
    pub gain_db: Outcome<f64>,
    /// Normalization actually used.
    pub normalization: TonalNormalization,
    /// Largest absolute difference over materially occupied bins, with its sign.
    pub largest: Outcome<TonalBin>,
    /// Complete curve including unobservable bins, DC and Nyquist.
    pub curve: Vec<TonalBin>,
}

/// Support actually compared by the alignment-dependent residual measurements.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub struct AlignmentSupport {
    /// Affine delay at the reference midpoint, B frames minus A frames.
    pub midpoint_delay_frames: f64,
    /// First reference frame included in the overlap.
    pub first_reference_frame: u64,
    /// Number of reference frames included.
    pub compared_frames: u64,
    /// Whether the fractional-delay evaluator was needed.
    pub fractional: bool,
}

/// All selected single-pair results. Unselected fields are `NotRequested`.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub struct TrackComparison {
    /// Original durations, even when no measurements are selected.
    pub duration: Duration,
    /// Null depth in dB (more negative is a deeper null).
    pub null_depth_db: Outcome<f64>,
    /// Tonal comparison.
    pub tonal_balance: Outcome<TonalBalance>,
    /// Relative speed.
    pub speed: Outcome<Speed>,
    /// Global polarity and stereo channel order.
    pub polarity_and_channels: Outcome<PolarityAndChannels>,
    /// Exact identity.
    pub same_audio: Outcome<SameAudio>,
    /// Album-only measurement, never computed for a single track.
    pub track_levels_db: Outcome<f64>,
    /// Peak local speed deviation in percent, relative to the fitted speed.
    pub timing_drift_percent: Outcome<f64>,
    /// Rolling residual statistics.
    pub residual_over_time: Outcome<ResidualSummary>,
    /// Alignment support, only when an alignment-dependent metric was attempted.
    pub alignment: Outcome<AlignmentSupport>,
}

/// Album values for the supplied ordered set of pairs. No track pairing is inferred.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub struct AlbumComparison {
    /// Original duration agreement for each pair, in caller order.
    pub durations: Vec<Duration>,
    /// Energy-pooled null depth.
    pub null_depth_db: Outcome<f64>,
    /// Energy-pooled spectra with album loudness normalization.
    pub tonal_balance: Outcome<TonalBalance>,
    /// Median track playback speed.
    pub speed: Outcome<Speed>,
    /// Common polarity/channel result, or mixed.
    pub polarity_and_channels: Outcome<PolarityAndChannels>,
    /// Exact-identity counts.
    pub same_audio: Outcome<SameAudioCount>,
    /// Largest absolute per-track loudness change after subtracting album offset.
    pub track_levels_db: Outcome<f64>,
    /// Worst peak drift across tracks.
    pub timing_drift_percent: Outcome<f64>,
    /// The complete summary of the track with the largest worst-window ratio.
    pub residual_over_time: Outcome<ResidualSummary>,
}

fn cant<T>(reason: &str) -> Outcome<T> {
    Outcome::CantTell(reason.to_owned())
}
fn requested<T>(
    selection: Measurements,
    m: Measurement,
    f: impl FnOnce() -> Outcome<T>,
) -> Outcome<T> {
    if selection.contains(m) {
        f()
    } else {
        Outcome::NotRequested
    }
}
fn duration(pair: Pair<'_>) -> Duration {
    Duration {
        sample_rate: pair.reference.format.sample_rate,
        reference_frames: pair.reference.frames() as u64,
        recording_frames: pair.recording.frames() as u64,
    }
}

// Exact gain accepts a positive binary64 rounded-product proof or an exact
// rational proportionality proof.
// Rounded multiplication is monotone in a positive gain's bit pattern.
// The common path tests a small bracket near a well-conditioned ratio;
// interval intersection handles subnormal products and ambiguous rounding.
fn exact_gain(pair: Pair<'_>, swap: bool, sign: f64) -> Option<f64> {
    let a = pair.reference;
    let b = pair.recording;
    if a.frames() != b.frames() || a.format.channels != b.format.channels {
        return None;
    }
    let channels = a.format.channels;
    let (i, &x) = a
        .samples
        .iter()
        .enumerate()
        .max_by(|(_, x), (_, y)| x.abs().total_cmp(&y.abs()))?;
    if x == 0.0 {
        return None;
    }
    let at = |i: usize| {
        b.samples[i / channels * channels + if swap { 1 - i % channels } else { i % channels }]
    };
    // Zero output throughout is not an audible gain-only equivalence.
    if at(i) == 0.0 {
        return None;
    }
    let g = sign * at(i) / x;
    if g.is_finite() && g > 0.0 {
        let bits = g.to_bits();
        for offset in [0_i64, -1, 1, -2, 2] {
            let Some(bits) = bits.checked_add_signed(offset) else {
                continue;
            };
            let g = f64::from_bits(bits);
            if g <= 0.0 || !g.is_finite() {
                continue;
            }
            let product = |x: f64| x * (sign * g);
            if (0..a.samples.len())
                .step_by((a.samples.len() / 127).max(1))
                .any(|i| product(a.samples[i]).to_bits() != at(i).to_bits())
            {
                continue;
            }
            if a.samples
                .iter()
                .enumerate()
                .all(|(i, &x)| product(x).to_bits() == at(i).to_bits())
            {
                return Some(g);
            }
        }
    }
    let rounded = || {
        let mut lo = 1_u64;
        let mut hi = f64::MAX.to_bits();
        // Examine the largest reference sample first; its rounding interval is
        // generally the narrowest. Then intersect all remaining constraints.
        for i in std::iter::once(i).chain(0..a.samples.len()) {
            let x = sign * a.samples[i];
            let y = at(i);
            if x.is_sign_negative() != y.is_sign_negative() {
                return None;
            }
            let x = x.abs();
            let y = y.abs();
            if x == 0.0 {
                if y != 0.0 {
                    return None;
                } else {
                    continue;
                }
            }
            let product = |bits: u64| x * f64::from_bits(bits);
            if product(lo) > y || product(hi) < y {
                return None;
            }
            if product(lo) < y {
                let mut left = lo;
                let mut right = hi;
                while left < right {
                    let mid = left + (right - left) / 2;
                    if product(mid) < y {
                        left = mid + 1;
                    } else {
                        right = mid;
                    }
                }
                lo = left;
            }
            if product(lo) != y {
                return None;
            }
            if product(hi) > y {
                let mut left = lo;
                let mut right = hi;
                while left < right {
                    let mid = left + (right - left).div_ceil(2);
                    if product(mid) > y {
                        right = mid - 1;
                    } else {
                        left = mid;
                    }
                }
                hi = left;
            }
        }
        Some(f64::from_bits(lo))
    };
    rounded().or_else(|| {
        // A rational gain need not be representable as one binary64 value.
        // Keep signed-zero compatibility, and report the rounded ratio only
        // after proving exact proportionality on the original samples.
        if !g.is_finite() || g <= 0.0 {
            return None;
        }
        let a0 = sign * a.samples[i];
        let b0 = at(i);
        a.samples
            .iter()
            .enumerate()
            .all(|(j, &x)| {
                let x = sign * x;
                let y = at(j);
                x.is_sign_negative() == y.is_sign_negative() && energy::proportional(x, y, a0, b0)
            })
            .then_some(g)
    })
}

fn same_audio(pair: Pair<'_>) -> SameAudio {
    let a = pair.reference;
    let b = pair.recording;
    if a.format.channels != b.format.channels || a.samples.len() != b.samples.len() {
        return SameAudio::Different;
    }
    if a.samples
        .iter()
        .zip(b.samples)
        .all(|(x, y)| x.to_bits() == y.to_bits())
    {
        return SameAudio::Same;
    }
    exact_gain(pair, false, 1.0).map_or(SameAudio::Different, |gain| SameAudio::SameAfterGain {
        gain,
    })
}

/// Sufficient statistics for selective track and album comparison caching.
#[cfg_attr(feature = "persistence", derive(serde::Serialize, serde::Deserialize))]
pub struct PairStatistics {
    selection: Measurements,
    report: TrackComparison,
    energy: Option<energy::NullEnergy>,
    tonal: Option<tonal::PairTonal>,
    loudness: Option<tonal::LoudnessPair>,
}

impl PairStatistics {
    /// Selection that produced the retained sufficient statistics.
    pub fn selection(&self) -> Measurements { self.selection }

    /// Borrow the complete selected track report.
    pub fn report(&self) -> &TrackComparison { &self.report }

    /// Merge disjoint additional rows for the same ordered pair and clock.
    /// The caller must verify source identity and reference provenance.
    pub fn merge(&mut self, additional: Self) -> Result<(), Error> {
        if self.report.duration != additional.report.duration
            || self.selection.bits() & additional.selection.bits() != 0 {
            return Err(Error::Configuration("incompatible cached pair extension"));
        }
        let requested = additional.selection;
        use Measurement as M;
        macro_rules! merge_row {
            ($row:ident, $field:ident) => {
                if requested.contains(M::$row) { self.report.$field = additional.report.$field; }
            };
        }
        merge_row!(NullDepth, null_depth_db);
        merge_row!(TonalBalance, tonal_balance);
        merge_row!(Speed, speed);
        merge_row!(PolarityAndChannels, polarity_and_channels);
        merge_row!(SameAudio, same_audio);
        merge_row!(TrackLevels, track_levels_db);
        merge_row!(TimingDrift, timing_drift_percent);
        merge_row!(ResidualOverTime, residual_over_time);
        if !matches!(additional.report.alignment, Outcome::NotRequested) {
            self.report.alignment = additional.report.alignment;
        }
        if requested.contains(M::NullDepth) || self.energy.is_none() { self.energy = additional.energy; }
        if additional.tonal.is_some() { self.tonal = additional.tonal; }
        if self.loudness.is_none() { self.loudness = additional.loudness; }
        self.selection = Measurements::from_bits(self.selection.bits() | requested.bits());
        Ok(())
    }

    /// Record negative native identity evidence for unlike original clocks.
    /// This does not decide tolerance-based equivalence on the common clock.
    pub fn mark_original_rate_mismatch(&mut self) {
        if self.selection.contains(Measurement::SameAudio) {
            self.report.same_audio = Outcome::Value(SameAudio::Different);
        }
    }

    /// Supply an identity result measured on the original decoded clock.
    /// Only the same-audio row is replaced; comparison statistics stay intact.
    pub fn set_original_same_audio(&mut self, outcome: Outcome<SameAudio>) {
        if self.selection.contains(Measurement::SameAudio) {
            self.report.same_audio = outcome;
        }
    }

    /// Derive a policy result from native identity and cached null evidence.
    /// Requires SameAudio and NullDepth in the raw selection. Call only on
    /// raw statistics, after native identity has replaced converted identity.
    pub fn same_audio_with_policy(&self, policy: SameAudioPolicy) -> Outcome<SameAudio> {
        match &self.report.same_audio {
            Outcome::Value(SameAudio::Different) => {},
            other => return other.clone(),
        }
        let depth = match &self.report.null_depth_db {
            Outcome::Value(value) => *value,
            Outcome::CantTell(reason) => return Outcome::CantTell(reason.clone()),
            Outcome::NotApplicable => return Outcome::NotApplicable,
            Outcome::NotRequested => return cant("same-audio null evidence was not measured"),
        };
        if depth.is_nan() { return cant("invalid same-audio null evidence"); }
        if depth > policy.maximum_null_db { return Outcome::Value(SameAudio::Different); }
        let Some(energy) = self.energy else { return cant("missing same-audio gain evidence"); };
        if energy.swapped { return Outcome::Value(SameAudio::Different); }
        let Some(gain) = energy.gain else { return cant("unresolved same-audio gain"); };
        if gain < 0.0 { return Outcome::Value(SameAudio::Different); }
        if (20.0 * gain.log10()).abs() <= policy.unity_gain_tolerance_db {
            Outcome::Value(SameAudio::SameWithinNull)
        } else {
            Outcome::Value(SameAudio::SameAfterGain { gain })
        }
    }

    /// Project a raw record into a policy-specific report for album reduction.
    /// Persist the raw record, never this projection: policies can change.
    pub fn with_same_audio_policy(mut self, policy: SameAudioPolicy) -> Self {
        self.report.same_audio = self.same_audio_with_policy(policy);
        self
    }

    /// Return only requested rows, preserving typed outcomes and alignment support.
    pub fn report_for(&self, selection: Measurements) -> TrackComparison {
        let mut r = self.report.clone();
        use Measurement as M;
        macro_rules! mask {
            ($row:ident, $field:ident) => {
                if !selection.contains(M::$row) { r.$field = Outcome::NotRequested; }
            };
        }
        mask!(NullDepth, null_depth_db);
        mask!(TonalBalance, tonal_balance);
        mask!(Speed, speed);
        mask!(PolarityAndChannels, polarity_and_channels);
        mask!(SameAudio, same_audio);
        mask!(TrackLevels, track_levels_db);
        mask!(TimingDrift, timing_drift_percent);
        mask!(ResidualOverTime, residual_over_time);
        if !selection.any(&[M::NullDepth, M::SameAudio, M::Speed, M::PolarityAndChannels, M::TimingDrift, M::ResidualOverTime]) {
            r.alignment = Outcome::NotRequested;
        }
        r
    }
}

pub(super) fn check_cancelled(cancelled: &dyn Fn() -> bool) -> Result<(), Error> {
    if cancelled() { Err(Error::Cancelled) } else { Ok(()) }
}

/// Measure a pair once and retain the statistics needed for both track and
/// album results. Cancellation is cooperative during long comparison stages.
pub fn measure_pair_statistics(
    pair: Pair<'_>,
    selection: Measurements,
    cancelled: &dyn Fn() -> bool,
) -> Result<PairStatistics, Error> {
    check_cancelled(cancelled)?;
    pair.validate()?;
    let mut work = analyze(pair, selection, true, cancelled)?;
    if let Some(spectra) = &work.tonal {
        work.report.tonal_balance = Outcome::Value(spectra.track(work.loudness.as_ref().and_then(|x| x.delta())));
    }
    check_cancelled(cancelled)?;
    Ok(work)
}

fn analyze(pair: Pair<'_>, selection: Measurements, album: bool, cancelled: &dyn Fn() -> bool) -> Result<PairStatistics, Error> {
    check_cancelled(cancelled)?;
    use Measurement as M;
    let mut report = TrackComparison {
        duration: duration(pair),
        null_depth_db: Outcome::NotRequested,
        tonal_balance: Outcome::NotRequested,
        speed: Outcome::NotRequested,
        polarity_and_channels: Outcome::NotRequested,
        same_audio: Outcome::NotRequested,
        track_levels_db: requested(selection, M::TrackLevels, || Outcome::NotApplicable),
        timing_drift_percent: Outcome::NotRequested,
        residual_over_time: Outcome::NotRequested,
        alignment: Outcome::NotRequested,
    };
    report.same_audio = requested(selection, M::SameAudio, || Outcome::Value(same_audio(pair)));
    check_cancelled(cancelled)?;
    let need_tonal = selection.contains(M::TonalBalance);
    let need_levels = album && selection.contains(M::TrackLevels);
    let (tonal, loudness) = if need_tonal || need_levels {
        let loudness = tonal::loudness_pair(pair, cancelled)?;
        let delta = loudness.delta();
        let spectra = if need_tonal {
            Some(tonal::PairTonal::new(pair, cancelled)?)
        } else {
            None
        };
        if !album {
            if let Some(spectra) = &spectra {
                report.tonal_balance = Outcome::Value(spectra.track(delta));
            }
        }
        (spectra, Some(loudness))
    } else {
        (None, None)
    };
    check_cancelled(cancelled)?;
    let drift =
        selection.contains(M::TimingDrift) && pair.reference_source == ReferenceSource::Digital;
    if selection.contains(M::TimingDrift) && !drift {
        report.timing_drift_percent = cant("reference A is not declared digital");
    }
    let mut energy = None;
    if drift
        || selection.any(&[
            M::NullDepth,
            M::Speed,
            M::PolarityAndChannels,
            M::ResidualOverTime,
        ])
    {
        match align::estimate(pair, cancelled) {
            Ok(model) => {
                report.alignment = Outcome::Value(model.support());
                report.speed = requested(selection, M::Speed, || model.speed());
                report.polarity_and_channels =
                    requested(selection, M::PolarityAndChannels, || model.polarity());
                if drift {
                    report.timing_drift_percent = align::drift(pair, &model, cancelled)?;
                }
                if selection.any(&[M::NullDepth, M::ResidualOverTime]) {
                    let result =
                        energy::residual(pair, &model, selection.contains(M::ResidualOverTime), cancelled)?;
                    match result {
                        Some((stats, windows)) => {
                            report.null_depth_db =
                                requested(selection, M::NullDepth, || stats.outcome());
                            report.residual_over_time =
                                requested(selection, M::ResidualOverTime, || windows);
                            energy = Some(stats);
                        }
                        None => {
                            report.null_depth_db = requested(selection, M::NullDepth, || {
                                cant("no usable reference energy in overlap")
                            });
                            report.residual_over_time =
                                requested(selection, M::ResidualOverTime, || {
                                    cant("no usable reference energy in overlap")
                                });
                        }
                    }
                }
            }
            Err(reason) => {
                report.alignment = cant(reason);
                report.speed = requested(selection, M::Speed, || cant(reason));
                report.polarity_and_channels =
                    requested(selection, M::PolarityAndChannels, || cant(reason));
                report.null_depth_db = requested(selection, M::NullDepth, || cant(reason));
                report.residual_over_time =
                    requested(selection, M::ResidualOverTime, || cant(reason));
                if drift {
                    report.timing_drift_percent = cant(reason);
                }
            }
        }
    }
    check_cancelled(cancelled)?;
    Ok(PairStatistics {
        selection,
        report,
        energy,
        tonal,
        loudness,
    })
}

/// Measure a single caller-supplied pair. The two sample rates must agree.
/// Input validation is performed even for an empty selection.
pub fn compare(pair: Pair<'_>, selection: Measurements) -> Result<TrackComparison, Error> {
    pair.validate()?;
    Ok(analyze(pair, selection, false, &|| false)?.report)
}

fn all_values<T: Clone>(
    tracks: &[TrackComparison],
    get: impl Fn(&TrackComparison) -> &Outcome<T>,
) -> Outcome<Vec<T>> {
    let mut values = Vec::with_capacity(tracks.len());
    let mut not_applicable = 0;
    for track in tracks {
        match get(track) {
            Outcome::Value(value) => values.push(value.clone()),
            Outcome::CantTell(reason) => return Outcome::CantTell(reason.clone()),
            Outcome::NotApplicable => not_applicable += 1,
            Outcome::NotRequested => return cant("paired track measurement missing"),
        }
    }
    if not_applicable == tracks.len() { Outcome::NotApplicable }
    else if not_applicable != 0 { cant("one or more paired tracks have no applicable value") }
    else { Outcome::Value(values) }
}
fn reduce<T: Clone, U>(
    tracks: &[TrackComparison],
    get: impl Fn(&TrackComparison) -> &Outcome<T>,
    f: impl FnOnce(Vec<T>) -> U,
) -> Outcome<U> {
    match all_values(tracks, get) {
        Outcome::Value(v) => Outcome::Value(f(v)),
        Outcome::CantTell(s) => Outcome::CantTell(s),
        Outcome::NotApplicable => Outcome::NotApplicable,
        Outcome::NotRequested => Outcome::NotRequested,
    }
}

/// Measure an album from explicitly supplied, complete track pairs. All pairs
/// share a sample rate. The caller owns album membership and missing-track policy.
/// No PCM is copied or concatenated. An unavailable track is never silently
/// dropped from a reducer that requires all tracks.
pub fn compare_album(
    pairs: &[Pair<'_>],
    selection: Measurements,
) -> Result<AlbumComparison, Error> {
    let first = pairs.first().ok_or(Error::Empty)?;
    for &pair in pairs {
        pair.validate()?;
        if pair.reference.format.sample_rate != first.reference.format.sample_rate {
            return Err(Error::Configuration(
                "album comparison requires one shared sample rate",
            ));
        }
    }
    reduce_album(pairs.iter().map(|&pair| analyze(pair, selection, true, &|| false)), selection)
}

/// Reduce caller-paired, already measured sufficient statistics. This does not
/// reopen or reanalyze audio. Records must cover the requested rows at one
/// common comparison rate.
pub fn compare_album_statistics(
    records: Vec<PairStatistics>,
    selection: Measurements,
) -> Result<AlbumComparison, Error> {
    reduce_album(records.into_iter().map(Ok), selection)
}

fn reduce_album(records: impl IntoIterator<Item = Result<PairStatistics, Error>>, selection: Measurements) -> Result<AlbumComparison, Error> {
    use Measurement as M;
    let mut rate = None;
    let mut tracks = Vec::new();
    let mut pooled_energy = energy::NullEnergy::empty();
    let mut tonal = selection
        .contains(M::TonalBalance)
        .then(tonal::AlbumTonal::new);
    let mut deltas = Vec::new();
    let mut loudness = selection
        .any(&[M::TonalBalance, M::TrackLevels])
        .then(tonal::AlbumLoudness::new);
    for work in records {
        let work = work?;
        let clock = work.report.duration.sample_rate;
        if work.selection.bits() & selection.bits() != selection.bits()
            || rate.is_some_and(|r| r != clock) {
            return Err(Error::Album("cached pair coverage or comparison rate differs"));
        }
        rate = Some(clock);
        if selection.contains(M::TonalBalance) && work.tonal.is_none() {
            return Err(Error::Album("cached pair has no tonal statistics"));
        }
        if selection.any(&[M::TonalBalance, M::TrackLevels]) && work.loudness.is_none() {
            return Err(Error::Album("cached pair has no loudness statistics"));
        }
        if let Some(value) = work.energy.filter(|_| selection.contains(M::NullDepth)) {
            pooled_energy.merge(value);
        }
        if let (Some(album), Some(track)) = (&mut tonal, work.tonal) {
            album.push(track)?;
        }
        if let (Some(album), Some(track)) = (&mut loudness, work.loudness) {
            if selection.contains(M::TrackLevels) {
                if let Some(delta) = track.delta() {
                    deltas.push(delta);
                }
            }
            album.push(track)?;
        }
        tracks.push(work.report);
    }
    if tracks.is_empty() { return Err(Error::Empty); }
    let album_delta = match loudness {
        Some(album) => album.finish()?,
        None => None,
    };
    let tonal_balance = match tonal {
        Some(album) => Outcome::Value(album.finish(album_delta)),
        None => Outcome::NotRequested,
    };
    let speed = requested(selection, M::Speed, || {
        reduce(
            &tracks,
            |t| &t.speed,
            |mut values| {
                values.sort_by(|a, b| a.percent.total_cmp(&b.percent));
                let n = values.len();
                let a = values[(n - 1) / 2];
                let b = values[n / 2];
                let percent = (a.percent + b.percent) * 0.5;
                Speed {
                    percent,
                    cents: 1200.0 * (percent / 100.0).ln_1p() / std::f64::consts::LN_2,
                    fit_scatter_percent: a.fit_scatter_percent.max(b.fit_scatter_percent),
                }
            },
        )
    });
    Ok(AlbumComparison {
        durations: tracks.iter().map(|t| t.duration).collect(),
        null_depth_db: requested(selection, M::NullDepth, || {
            reduce(&tracks, |t| &t.null_depth_db, |_| pooled_energy.depth())
        }),
        tonal_balance,
        speed,
        polarity_and_channels: requested(selection, M::PolarityAndChannels, || {
            reduce(
                &tracks,
                |t| &t.polarity_and_channels,
                |v| {
                    if v.iter().all(|x| *x == v[0]) {
                        v[0]
                    } else {
                        PolarityAndChannels::Mixed
                    }
                },
            )
        }),
        same_audio: requested(selection, M::SameAudio, || {
            reduce(
                &tracks,
                |t| &t.same_audio,
                |v| SameAudioCount {
                    same: v.iter().filter(|x| matches!(x, SameAudio::Same | SameAudio::SameWithinNull)).count(),
                    same_after_gain: v
                        .iter()
                        .filter(|x| matches!(x, SameAudio::SameAfterGain { .. }))
                        .count(),
                    total: v.len(),
                },
            )
        }),
        track_levels_db: requested(selection, M::TrackLevels, || {
            if deltas.len() != tracks.len() {
                return cant("integrated loudness unavailable for a paired track");
            }
            let Some(offset) = album_delta else {
                return cant("album integrated loudness unavailable");
            };
            Outcome::Value(
                deltas
                    .iter()
                    .map(|d| (d - offset).abs())
                    .fold(0.0, f64::max),
            )
        }),
        timing_drift_percent: requested(selection, M::TimingDrift, || {
            reduce(
                &tracks,
                |t| &t.timing_drift_percent,
                |v| v.into_iter().fold(0.0, f64::max),
            )
        }),
        residual_over_time: requested(selection, M::ResidualOverTime, || {
            reduce(
                &tracks,
                |t| &t.residual_over_time,
                |v| {
                    v.into_iter()
                        .max_by(|a, b| {
                            a.worst_db
                                .partial_cmp(&b.worst_db)
                                .unwrap_or(Ordering::Equal)
                        })
                        .expect("nonempty album")
                },
            )
        }),
    })
}
