import asyncio
import zmq
import zmq.asyncio
from can_utils import build_frame, parse_frame

# --- Configuration ---
TX_PORT = 5555  # Port to send bytes to TX Flowgraph
RX_PORT = 5556  # Port to receive bytes from RX Flowgraph

# My Node ID (change this for different Pis!)
MY_NODE_ID = 0x123 

async def tx_task(pub_socket):
    """
    Transmits a dummy frame every 1 second.
    """
    counter = 0
    print(f"[TX] Started. Sending to port {TX_PORT}...")
    
    while True:
        # Create a dummy payload (e.g., "Hello 0")
        payload = f"Ping {counter}".encode('utf-8')
        
        # Build the frame
        frame = build_frame(MY_NODE_ID, payload)
        
        # Send it to GNU Radio
        await pub_socket.send(frame)
        print(f"[TX] Sent Frame: ID={hex(MY_NODE_ID)} Data={payload}")
        
        counter += 1
        await asyncio.sleep(2.0) # Wait 2 seconds

async def rx_task(pull_socket):
    """
    Listens for incoming frames from GNU Radio.
    """
    print(f"[RX] Started. Listening on port {RX_PORT}...")
    
    while True:
        # Wait for a message from GNU Radio (this blocks until data arrives)
        frame_bytes = await pull_socket.recv()
        
        # Parse it
        can_id, data = parse_frame(frame_bytes)
        
        if can_id is not None:
            print(f"    [RX] RECEIVED! ID={hex(can_id)} Data={data}")
        else:
            print(f"    [RX] Received invalid frame (len={len(frame_bytes)})")

async def main():
    # 1. Setup ZMQ Context
    ctx = zmq.asyncio.Context()
    
    # 2. Setup TX Socket (PUB pattern)
    # We 'bind' here because we are the source of data for the flowgraph
    tx_sock = ctx.socket(zmq.PUB)
    tx_sock.bind(f"tcp://127.0.0.1:{TX_PORT}")
    
    # 3. Setup RX Socket (PULL pattern)
    # We 'connect' here because the flowgraph is the PUSH source (it binds)
    # Note: Depending on how you start GRC, you might need to 'bind' here instead.
    # If GRC PUSH Sink is set to 'Bind', use 'connect' here. 
    # If GRC PUSH Sink is set to 'Connect', use 'bind' here.
    # Standard GRC PUSH Sink usually binds, so we connect.
    rx_sock = ctx.socket(zmq.PULL)
    rx_sock.connect(f"tcp://127.0.0.1:{RX_PORT}")
    
    # 4. Run both tasks forever
    await asyncio.gather(
        tx_task(tx_sock),
        rx_task(rx_sock)
    )

if __name__ == "__main__":
    try:
        asyncio.run(main())
    except KeyboardInterrupt:
        print("\nStopping WiCAN Node...")