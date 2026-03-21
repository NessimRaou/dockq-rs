use crate::error::DockQError;
use crate::structure::ResidueRecord;

#[derive(Clone, Debug)]
pub(crate) struct AlignedPartner {
    pub(crate) model: Vec<ResidueRecord>,
    pub(crate) native: Vec<ResidueRecord>,
}

pub(crate) fn align_partner_group(
    model_chains: &[Vec<ResidueRecord>],
    native_chains: &[Vec<ResidueRecord>],
) -> Result<AlignedPartner, DockQError> {
    let mut model = Vec::new();
    let mut native = Vec::new();

    for (model_chain, native_chain) in model_chains.iter().zip(native_chains.iter()) {
        let aligned_pairs = align_chain_residues(model_chain, native_chain)?;
        for (model_residue, native_residue) in aligned_pairs {
            model.push(model_residue);
            native.push(native_residue);
        }
    }

    Ok(AlignedPartner { model, native })
}

fn align_chain_residues(
    model_residues: &[ResidueRecord],
    native_residues: &[ResidueRecord],
) -> Result<Vec<(ResidueRecord, ResidueRecord)>, DockQError> {
    let chain_id = native_residues
        .first()
        .map(|residue| residue.key.chain_id.clone())
        .or_else(|| {
            model_residues
                .first()
                .map(|residue| residue.key.chain_id.clone())
        })
        .unwrap_or_else(|| String::from("?"));

    let model_sequence: Vec<char> = model_residues
        .iter()
        .map(|residue| residue.sequence_code)
        .collect();
    let native_sequence: Vec<char> = native_residues
        .iter()
        .map(|residue| residue.sequence_code)
        .collect();
    let aligned_pairs = identical_alignment_pairs(&model_sequence, &native_sequence);

    if aligned_pairs.is_empty() {
        return Err(DockQError::NoAlignedResidues { chain_id });
    }

    Ok(aligned_pairs
        .into_iter()
        .map(|(model_index, native_index)| {
            (
                model_residues[model_index].clone(),
                native_residues[native_index].clone(),
            )
        })
        .collect())
}

fn identical_alignment_pairs(model: &[char], native: &[char]) -> Vec<(usize, usize)> {
    const MATCH_SCORE: i32 = 2;
    const MISMATCH_SCORE: i32 = -1;
    const GAP_SCORE: i32 = -2;

    let mut scores = vec![vec![0_i32; native.len() + 1]; model.len() + 1];

    for i in 1..=model.len() {
        scores[i][0] = scores[i - 1][0] + GAP_SCORE;
    }
    for j in 1..=native.len() {
        scores[0][j] = scores[0][j - 1] + GAP_SCORE;
    }

    for i in 1..=model.len() {
        for j in 1..=native.len() {
            let diagonal = scores[i - 1][j - 1]
                + if model[i - 1] == native[j - 1] {
                    MATCH_SCORE
                } else {
                    MISMATCH_SCORE
                };
            let up = scores[i - 1][j] + GAP_SCORE;
            let left = scores[i][j - 1] + GAP_SCORE;
            scores[i][j] = diagonal.max(up).max(left);
        }
    }

    let mut aligned_pairs = Vec::new();
    let mut i = model.len();
    let mut j = native.len();

    while i > 0 || j > 0 {
        let diagonal_score = if i > 0 && j > 0 {
            Some(
                scores[i - 1][j - 1]
                    + if model[i - 1] == native[j - 1] {
                        MATCH_SCORE
                    } else {
                        MISMATCH_SCORE
                    },
            )
        } else {
            None
        };
        let up_score = if i > 0 {
            Some(scores[i - 1][j] + GAP_SCORE)
        } else {
            None
        };

        if let Some(diagonal) = diagonal_score {
            if scores[i][j] == diagonal {
                i -= 1;
                j -= 1;
                if model[i] == native[j] {
                    aligned_pairs.push((i, j));
                }
                continue;
            }
        }

        if let Some(up) = up_score {
            if scores[i][j] == up {
                i -= 1;
                continue;
            }
        }

        if j > 0 {
            j -= 1;
        }
    }

    aligned_pairs.reverse();
    aligned_pairs
}
