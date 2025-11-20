# WiCAN: Wireless Controller Area Network

## Project Overview
WiCAN is a research project aiming to replicate the dominant/recessive bitwise arbitration mechanism of the wired CAN bus using a wireless physical layer. The system uses Dual-Frequency On-Off Keying (OOK) to mimic the "Wired-AND" behavior required for CAN arbitration.

## System Architecture
The system follows a decoupled **"Pilot & Engine"** architecture connected via ZeroMQ.

### 1. The Pilot (Application Layer)
* **Language:** Python (asyncio)
* **File:** `app/run_loop.py`
* **Function:** Manages the CAN state machine, constructs frames, and handles arbitration logic.
* **IO:** Sends raw bytes to TX; Receives decoded bytes from RX.

### 2. The Engine (Physical Layer)
* **Framework:** GNU Radio
* **Current Status:** Historically implemented using `.grc` flowgraphs for hardware (rpitx/RTL-SDR).
* **Transition:** We are moving to a **Pure Virtual Simulation** to debug synchronization logic without hardware constraints.

## Communication Specifications (Virtual)
Even in simulation, we strictly adhere to the physical frequency plan to ensure logic validity.

* **Baseband Sample Rate:** 125 kHz (or 2.4 MHz if oversampling)
* **Dominant Tone ($f_D$):** +20 kHz (Logic '0')
* **Recessive Tone ($f_R$):** +50 kHz (Logic '1')
* **Arbitration Rule:** Energy at $f_D$ > Threshold $\implies$ Bit is '0' (regardless of $f_R$).

## Interface Definitions (ZMQ)
* **TX Input (Pilot -> Engine):** `tcp://127.0.0.1:5555` (PUB/SUB)
* **RX Output (Engine -> Pilot):** `tcp://127.0.0.1:5556` (PUSH/PULL)

---

## Development Goal: Virtual Pipeline Migration

**Objective:** Create a "Digital Twin" of the PHY layer using pure Python GNU Radio scripts, removing the dependency on XML `.grc` files and physical SDR hardware.

### Current Blocker
The previous hardware implementation failed to synchronize reliably because the TX stream lacked a Preamble and Access Code. The virtual implementation **must** solve this.

### Instructions 
If you are working on this repository, please execute the following:

1.  **Ignore `.grc` files:** Do not edit existing XML flowgraphs.
2.  **Create `simulation/sim_wican.py`:**
    * Implement a pure Python GNU Radio top block.
    * **TX Chain:** ZMQ SUB Source $\to$ **Packet Encoder** (Add Access Code) $\to$ OOK Modulation.
    * **Channel:** Add a `channel_model` block (configurable noise/freq offset).
    * **RX Chain:** Frequency Filter $\to$ Energy Detect $\to$ **Packet Decoder** (Sync to Access Code) $\to$ ZMQ PUSH Sink.
    * **Timing:** You **MUST** include a `Throttle` block to sync simulation speed to real-time.
3.  **Create `run_sim.py`:**
    * A script to launch `sim_wican.py` as a subprocess, then start `app/run_loop.py`.

## Repository Structure
/wican ├── /app # Python Application Logic │ ├── run_loop.py │ └── can_utils.py ├── /grc # Legacy Hardware Flowgraphs (Reference Only) ├── /simulation # NEW: Virtual PHY Implementation └── requirements.txt
