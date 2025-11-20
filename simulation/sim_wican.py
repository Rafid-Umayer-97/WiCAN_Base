"""WiCAN Pure Software Simulation Flowgraph.

This script builds a GNU Radio top block that mirrors the WiCAN
transmitter/receiver chains without any RF hardware. It consumes raw
CAN frame bytes from the existing pilot application (via ZMQ on port
5555), frames them with a preamble plus access code, modulates them
into dual-tone OOK, passes the signal through a configurable channel
model, demodulates/decodes, and publishes recovered bytes back out on
port 5556.
"""
from __future__ import annotations

import argparse

from gnuradio import analog
from gnuradio import blocks
from gnuradio import channels
from gnuradio import digital
from gnuradio import filter
from gnuradio import gr


class WiCANSimulation(gr.top_block):
    """Pure software WiCAN modem using GNU Radio blocks."""

    def __init__(
        self,
        sample_rate: float = 125_000.0,
        tone_dominant: float = 20_000.0,
        tone_recessive: float = 50_000.0,
        access_code: int = 0x930B51DE,
        preamble_bytes: bytes | None = None,
        zmq_tx: str = "tcp://127.0.0.1:5555",
        zmq_rx: str = "tcp://127.0.0.1:5556",
        noise_voltage: float = 0.001,
        frequency_offset: float = 0.0,
    ) -> None:
        super().__init__("wican_sim")

        self.sample_rate = sample_rate
        self.tone_dominant = tone_dominant
        self.tone_recessive = tone_recessive
        self.access_code = access_code
        self.preamble_bytes = preamble_bytes or (b"\xAA" * 4)
        self.access_code_bits = f"{access_code:032b}"
        self.zmq_tx = zmq_tx
        self.zmq_rx = zmq_rx
        self.noise_voltage = noise_voltage
        self.frequency_offset = frequency_offset

        # --- ZMQ plumbing ---
        # Pilot publishes raw frame bytes on 5555; we subscribe and treat each
        # message as a packet (tagged with length).
        self.socket_sub = blocks.socket_pdu("SUB", zmq_tx, 100, False)
        self.pdu_to_stream = blocks.pdu_to_tagged_stream(blocks.byte_t, "packet_len")

        # --- Framing ---
        self.packet_encoder = self._make_packet_encoder()

        # --- Bit handling ---
        self.unpacker = blocks.unpack_k_bits_bb(8)

        # --- Tone generation for dual-tone OOK ---
        self.bit_to_float = blocks.uchar_to_float()
        self.bit_invert = blocks.xor_const_bb(1)
        self.inverted_to_float = blocks.uchar_to_float()

        self.sig_dom = analog.sig_source_c(sample_rate, analog.GR_COS_WAVE, tone_dominant, 1.0)
        self.sig_rec = analog.sig_source_c(sample_rate, analog.GR_COS_WAVE, tone_recessive, 1.0)

        # Constant zero stream used to force imag=0 for amplitude control
        self.zero_float = blocks.vector_source_f([0.0], True)

        # Multiply bits with tone energy. Multiply complex by scalar float using float_to_complex helper.
        self.dom_amp_c = blocks.float_to_complex()
        self.rec_amp_c = blocks.float_to_complex()
        self.dom_mul = blocks.multiply_vcc(1)
        self.rec_mul = blocks.multiply_vcc(1)

        self.tx_adder = blocks.add_vcc(1)

        # --- Throttle to stabilize simulation time ---
        self.throttle = blocks.throttle(gr.sizeof_gr_complex, sample_rate, True)

        # --- Channel model ---
        self.chan = channels.channel_model(
            noise_voltage=noise_voltage,
            frequency_offset=frequency_offset / sample_rate,
            epsilon=1.0,
            taps=[1.0 + 0j],
            noise_seed=0,
            block_tags=False,
        )

        # --- Receiver filtering ---
        dom_taps = filter.firdes.band_pass(1.0, sample_rate, tone_dominant - 5_000, tone_dominant + 5_000, 500, filter.firdes.WIN_HAMMING)
        rec_taps = filter.firdes.band_pass(1.0, sample_rate, tone_recessive - 5_000, tone_recessive + 5_000, 500, filter.firdes.WIN_HAMMING)
        self.dom_filter = filter.fir_filter_ccf(1, dom_taps)
        self.rec_filter = filter.fir_filter_ccf(1, rec_taps)

        self.dom_energy = blocks.complex_to_mag_squared()
        self.rec_energy = blocks.complex_to_mag_squared()

        # Dominant wins if energy difference is positive.
        self.energy_diff = blocks.sub_ff()

        # Binary slicer expects float -> bit (0/1).
        self.slicer = digital.binary_slicer_fb()
        self.pack_bits = blocks.pack_k_bits_bb(8)

        # --- Packet decode ---
        self.packet_decoder = self._make_packet_decoder()
        self.stream_to_pdu = blocks.tagged_stream_to_pdu(blocks.byte_t, "packet_len")
        self.socket_push = blocks.socket_pdu("PUSH", zmq_rx, 100, False)

        self._connect_flowgraph()

    def _make_packet_encoder(self):
        """Create a packet encoder with preamble + access code."""
        try:
            # GNU Radio <3.10 compatibility
            return digital.packet_encoder(
                samples_per_symbol=1,
                bits_per_symbol=1,
                preamble=self.preamble_bytes,
                access_code=self.access_code_bits,
                pad_for_usrp=False,
                len_tag_key="packet_len",
            )
        except AttributeError:
            # Fallback to the newer block signature (packet_encoder_default)
            return digital.packet_encoder_bc(
                preamble=self.preamble_bytes,
                access_code=self.access_code_bits,
                len_tag_key="packet_len",
            )

    def _make_packet_decoder(self):
        """Create a packet decoder that matches the encoder settings."""
        try:
            return digital.packet_decoder(
                access_code=self.access_code_bits,
                threshold=0,
                len_tag_key="packet_len",
            )
        except AttributeError:
            return digital.packet_decoder_bc(
                access_code=self.access_code_bits,
                threshold=0,
                len_tag_key="packet_len",
            )

    def _connect_flowgraph(self):
        # Message domain: receive PDU -> encode -> tagged stream
        self.msg_connect(self.socket_sub, "pdus", self.packet_encoder, "pdus")
        self.msg_connect(self.packet_encoder, "out", self.pdu_to_stream, "pdus")

        # Stream domain: bytes -> bits
        self.connect(self.pdu_to_stream, self.unpacker)

        # Map bits to dominant/recessive amplitudes
        self.connect(self.unpacker, self.bit_to_float)
        self.connect(self.unpacker, self.bit_invert)
        self.connect(self.bit_invert, self.inverted_to_float)

        # Prepare complex amplitude control streams (imaginary input = 0)
        self.connect(self.bit_to_float, (self.rec_amp_c, 0))
        self.connect(self.zero_float, (self.rec_amp_c, 1))
        self.connect(self.inverted_to_float, (self.dom_amp_c, 0))
        self.connect(self.zero_float, (self.dom_amp_c, 1))

        # Apply amplitudes to tones
        self.connect(self.sig_dom, (self.dom_mul, 0))
        self.connect(self.dom_amp_c, (self.dom_mul, 1))

        self.connect(self.sig_rec, (self.rec_mul, 0))
        self.connect(self.rec_amp_c, (self.rec_mul, 1))

        # Sum the two tones (only one is active per bit)
        self.connect(self.dom_mul, (self.tx_adder, 0))
        self.connect(self.rec_mul, (self.tx_adder, 1))

        # Throttle to keep the simulation in real time
        self.connect(self.tx_adder, self.throttle, self.chan)

        # Receiver filters
        self.connect(self.chan, self.dom_filter, self.dom_energy)
        self.connect(self.chan, self.rec_filter, self.rec_energy)

        # Compute energy difference (dominant - recessive)
        self.connect(self.dom_energy, (self.energy_diff, 0))
        self.connect(self.rec_energy, (self.energy_diff, 1))

        # Slice back to bits and re-pack into bytes
        self.connect(self.energy_diff, self.slicer, self.pack_bits)

        # Packet decode and publish via ZMQ
        self.connect(self.pack_bits, self.packet_decoder)
        self.msg_connect(self.packet_decoder, "out", self.stream_to_pdu, "pdus")
        self.msg_connect(self.stream_to_pdu, "pdus", self.socket_push, "pdus")


def main():
    parser = argparse.ArgumentParser(description="Pure GNU Radio WiCAN Simulation")
    parser.add_argument("--sample-rate", type=float, default=125_000.0)
    parser.add_argument("--tone-d", type=float, default=20_000.0, help="Dominant tone offset (Hz)")
    parser.add_argument("--tone-r", type=float, default=50_000.0, help="Recessive tone offset (Hz)")
    parser.add_argument("--access-code", type=lambda x: int(x, 0), default=0x930B51DE)
    parser.add_argument("--noise", type=float, default=0.001, help="Channel noise voltage")
    parser.add_argument("--freq-offset", type=float, default=0.0, help="Frequency offset (Hz)")
    parser.add_argument("--zmq-tx", default="tcp://127.0.0.1:5555")
    parser.add_argument("--zmq-rx", default="tcp://127.0.0.1:5556")

    args = parser.parse_args()

    tb = WiCANSimulation(
        sample_rate=args.sample_rate,
        tone_dominant=args.tone_d,
        tone_recessive=args.tone_r,
        access_code=args.access_code,
        zmq_tx=args.zmq_tx,
        zmq_rx=args.zmq_rx,
        noise_voltage=args.noise,
        frequency_offset=args.freq_offset,
    )

    try:
        tb.start()
        tb.wait()
    except KeyboardInterrupt:
        pass
    finally:
        tb.stop()
        tb.wait()


if __name__ == "__main__":
    main()
