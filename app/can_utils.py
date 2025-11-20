import struct

def build_frame(can_id, data):
    """
    Packs a CAN frame into bytes.
    Format: [ID (2 bytes)] [DLC (1 byte)] [Data (0-8 bytes)]
    """
    # Ensure data is bytes
    if isinstance(data, str):
        data = data.encode('utf-8')
    
    dlc = len(data)
    if dlc > 8:
        raise ValueError("Data too long for standard CAN frame (max 8 bytes)")
        
    # Pack ID as 2-byte integer (big endian), DLC as 1 byte
    # H = unsigned short (2 bytes), B = unsigned char (1 byte)
    header = struct.pack('>HB', can_id, dlc)
    
    return header + data

def parse_frame(frame_bytes):
    """
    Unpacks bytes back into ID, DLC, and Data.
    """
    if len(frame_bytes) < 3:
        return None, None # Frame too short
        
    # Unpack header
    can_id, dlc = struct.unpack('>HB', frame_bytes[:3])
    
    # Extract data
    data = frame_bytes[3:3+dlc]
    
    return can_id, data