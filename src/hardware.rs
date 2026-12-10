use crate::{Error, Result};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Backend {
    Avx2,
    Neon,
}

/// Runtime-validated permission to execute the architecture's SIMD kernels.
#[derive(Clone, Copy, Debug)]
pub struct Hardware(Backend);

impl Hardware {
    pub fn detect() -> Result<Self> {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            return Ok(Self(Backend::Avx2));
        }
        #[cfg(target_arch = "aarch64")]
        if std::arch::is_aarch64_feature_detected!("neon") {
            return Ok(Self(Backend::Neon));
        }
        Err(Error::UnsupportedHardware)
    }

    pub const fn backend(self) -> Backend {
        self.0
    }

    pub(crate) fn find_byte(self, bytes: &[u8], needle: u8) -> Option<usize> {
        #[cfg(target_arch = "x86_64")]
        return kira_simd::x86::avx2::find_byte(bytes, needle);
        #[cfg(target_arch = "aarch64")]
        // SAFETY: Hardware can only be constructed after runtime detection.
        return unsafe { find_neon(bytes, needle) };
        #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
        {
            let _ = (bytes, needle);
            unreachable!("unsupported hardware cannot create a Hardware token")
        }
    }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn find_neon(bytes: &[u8], needle: u8) -> Option<usize> {
    use std::arch::aarch64::{vceqq_u8, vdupq_n_u8, vld1q_u8, vmaxvq_u8};

    let target = vdupq_n_u8(needle);
    let mut chunks = bytes.chunks_exact(16);
    for (index, chunk) in chunks.by_ref().enumerate() {
        // SAFETY: chunks_exact yields exactly 16 readable bytes and vld1q supports unaligned loads.
        let input = unsafe { vld1q_u8(chunk.as_ptr()) };
        if vmaxvq_u8(vceqq_u8(input, target)) != 0 {
            return chunk
                .iter()
                .position(|byte| *byte == needle)
                .map(|offset| index * 16 + offset);
        }
    }
    let tail = chunks.remainder();
    tail.iter()
        .position(|byte| *byte == needle)
        .map(|offset| bytes.len() - tail.len() + offset)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn delimiter_matches_slice_oracle_for_offsets_and_tails() {
        let hardware = Hardware::detect().unwrap();
        for len in 0..100 {
            let mut bytes = vec![b'A'; len];
            assert_eq!(hardware.find_byte(&bytes, b'\n'), None);
            for offset in 0..len {
                bytes[offset] = b'\n';
                assert_eq!(hardware.find_byte(&bytes, b'\n'), Some(offset));
                bytes[offset] = b'A';
            }
        }
    }
}
