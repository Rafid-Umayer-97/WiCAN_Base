%% WiCAN Plot: Goodput vs SNR
% Generates: Goodput (kbps) vs SNR for different processing gains (Nspb).
% Metric: Payload bits successfully delivered per second (Arbitration Win + CRC Pass).
clear; close all; clc;
rng(7);

%% ----------------------- Base parameters --------------------------------
p0.Fs   = 2.4e6;          % sample rate (Hz)
p0.Nspb = 10;             % samples per bit (default, will vary in loop)
p0.Rb   = p0.Fs / p0.Nspb;
p0.A0   = 1.0;
p0.A1   = 0.85;
p0.idleBits = 18;         
% IDs (lower ID should win)
id_node1 = hex2dec('156');
id_node2 = hex2dec('155');
truthWinner = 2;          % because 0x155 < 0x156

%% ----------------------- Simulation Loop --------------------------------
SNRs = 0:3:30;
nTrialsPerSNR = 400;          % Increase for smoother curves
NspbList = [6 10 16];         % Different bit-rates
DLC = 8;                      % Payload bytes
payloadBits = 8*DLC;

Goodput_kbps = zeros(numel(NspbList), numel(SNRs));
Psucc = zeros(numel(NspbList), numel(SNRs));

fprintf('Running Goodput Simulation...\n');

for ni = 1:numel(NspbList)
    pG = p0;
    pG.Nspb = NspbList(ni);
    pG.Rb   = pG.Fs / pG.Nspb;
    
    % --- CRITICAL CONFIGURATION FOR GOODPUT ---
    % 1. Orthogonal tones on integer DFT bins (Rectangular window)
    pG.k0 = 1;        % dominant tone bin
    pG.k1 = 2;        % recessive tone bin
    pG.f0 = pG.k0 * pG.Rb;
    pG.f1 = pG.k1 * pG.Rb;
    
    % 2. Rectangular window preserves perfect bin orthogonality
    pG.useWindow = false;
    
    % 3. Dominant detection threshold factor
    pG.tauFactor = 7.0;
    
    % 4. Leakage compensation: subtract rho*E1 from E0
    pG.rho = 0.02;
    pG.nodeCFOHz = 0; % Clean baseline
    
    % Calculate frame time (seconds per attempt)
    tmpPayload = uint8(zeros(1, DLC));
    tmpFrame   = can_build_frame_11bit(id_node2, tmpPayload);
    frameBits  = numel(tmpFrame);
    frameTime  = frameBits / pG.Rb;     
    
    fprintf('  Processing Nspb = %d (%.0f kbps)...\n', pG.Nspb, pG.Rb/1e3);
    
    for si = 1:numel(SNRs)
        snrdb = SNRs(si);
        succ = 0;
        for tr = 1:nTrialsPerSNR
            d1 = uint8(randi([0 255], 1, DLC));
            d2 = uint8(randi([0 255], 1, DLC));
            b1 = can_build_frame_11bit(id_node1, d1);
            b2 = can_build_frame_11bit(id_node2, d2);
            
            % Run specialized Goodput Simulation
            s = wican_sim_two_nodes_goodput(b1, b2, pG, snrdb);
            
            % Evaluate Success
            bhat = s.busBits_hat(1:frameBits);
            [ok, fr] = can_parse_frame_11bit(bhat);
            
            % Success = Correct Winner AND CRC Pass AND Correct Data
            if (s.winner_hat == truthWinner) && ok && (fr.dlc == DLC) && (fr.id == id_node2)
                succ = succ + 1;
            end
        end
        Psucc(ni, si) = succ / nTrialsPerSNR;
        Goodput_kbps(ni, si) = (payloadBits * Psucc(ni, si) / frameTime) / 1e3;
    end
end

%% ----------------------- Plotting ---------------------------------------
f_gp = figure('Name','WiCAN Goodput vs SNR','Color','w','Units','inches','Position',[0 0 5 4]);
hold on; grid on; box on;

% Define markers to ensure lines are distinguishable in B&W print
markers = {'o', 's', '^', 'd', 'v'};

for ni = 1:numel(NspbList)
    Rb_kbps = (p0.Fs / NspbList(ni))/1e3;
    mk = markers{mod(ni-1, numel(markers))+1};
    
    plot(SNRs, Goodput_kbps(ni,:), [mk '-'], 'LineWidth', 1.5, 'MarkerSize', 6, ...
        'DisplayName', sprintf('N_{spb}=%d (R_b=%.0f kbps)', NspbList(ni), Rb_kbps));
end

xlabel('SNR (dB)');
ylabel('Goodput (kbps)');
% title(sprintf('WiCAN: Goodput (DLC=%d)', DLC)); % Optional title

lgd = legend('Location','northwest');
set(lgd, 'FontSize', 14);
set(gca, 'FontSize', 16, 'FontName', 'Times New Roman');

exportgraphics(f_gp, 'WiCAN_Goodput_Fixed.pdf', 'ContentType', 'vector');
fprintf('Done. Saved to WiCAN_Goodput_Fixed.pdf\n');

%% ============================= LOCAL FUNCTIONS ==========================

function s = wican_sim_two_nodes_goodput(bits1, bits2, p, SNRdB)
% Two-node arbitration + bus-bit detection for performance sweeps.
% Uses leakage-compensated dominant detection:
%   score0 = E0 - rho*E1;  declare 0 if score0 >= tau0 else 1
    N  = p.Nspb;
    Fs = p.Fs;
    L1 = numel(bits1);
    L2 = numel(bits2);
    Lmax = max(L1, L2);
    busBits_hat = ones(1, Lmax);
    active1 = true; active2 = true;
    winner_hat = 0;
    % Per-bit time
    t = (0:N-1).'/Fs;
    % Window
    if isfield(p,'useWindow') && ~p.useWindow
        win = ones(N,1);
    else
        win = 0.5 - 0.5*cos(2*pi*(0:N-1)'/(N-1)); % Hann
    end
    Swin = sum(win.^2);
    % Matched filters
    lo0 = exp(-1j*2*pi*p.f0*t);
    lo1 = exp(-1j*2*pi*p.f1*t);
    % Global complex noise variance
    Pnom = 0.5*(p.A0^2 + p.A1^2);
    sigma2 = Pnom / (10^(SNRdB/10));
    noise = @(N) sqrt(sigma2/2)*(randn(N,1)+1j*randn(N,1));
    % Dominant detection threshold (noise-based)
    tau0 = p.tauFactor * sigma2 * Swin;
    for k = 1:Lmax
        b1 = 1; b2 = 1;
        if k <= L1, b1 = bits1(k); end
        if k <= L2, b2 = bits2(k); end
        y = complex(zeros(N,1));
        if active1 && (k <= L1)
            x1 = tone_for_bit_cx_node(b1, p, t, 0);
            pRay = true; % Local toggle if needed, else assume from context or fixed
            if pRay
                h1 = (randn + 1j*randn)/sqrt(2);
            else
                h1 = 1;
            end
            y = y + h1*x1;
        end
        if active2 && (k <= L2)
            x2 = tone_for_bit_cx_node(b2, p, t, 0);
            if pRay
                h2 = (randn + 1j*randn)/sqrt(2);
            else
                h2 = 1;
            end
            y = y + h2*x2;
        end
        y = y + noise(N);
        ys = y .* win;
        z0 = sum(ys .* lo0);
        z1 = sum(ys .* lo1);
        E0 = abs(z0)^2;
        E1 = abs(z1)^2;
        % ===== Robust dominant detection (fixes high-SNR collapse) =====
        score0 = E0 - p.rho * E1;
        if score0 >= tau0
            bhat = 0;
        else
            bhat = 1;
        end
        busBits_hat(k) = bhat;
        % Arbitration: node loses if it sends 1 but bus is 0
        if active1 && (k <= L1) && (b1 == 1) && (bhat == 0)
            active1 = false;
        end
        if active2 && (k <= L2) && (b2 == 1) && (bhat == 0)
            active2 = false;
        end
        if winner_hat == 0
            if active1 && ~active2, winner_hat = 1; end
            if active2 && ~active1, winner_hat = 2; end
        end
    end
    s.busBits_hat = busBits_hat;
    s.winner_hat  = winner_hat;
end

function x = tone_for_bit_cx_node(b, p, t, df)
% Complex tone for 0/1 with node-specific CFO df (Hz).
    phi = 2*pi*rand;
    if b == 0
        f = p.f0 + df;
        x = p.A0 * exp(1j*(2*pi*f*t + phi));
    else
        f = p.f1 + df;
        x = p.A1 * exp(1j*(2*pi*f*t + phi));
    end
end

% --- CAN HELPERS ---
function bits = can_build_frame_11bit(can_id, dataBytes)
    dlc = numel(dataBytes);
    sof = 0; idBits  = int2bits(can_id, 11);
    rtr = 0; ide = 0; r0 = 0; dlcBits = int2bits(dlc, 4);
    dataBits = [];
    for i = 1:dlc, dataBits = [dataBits, int2bits(dataBytes(i), 8)]; end
    core = [sof, idBits, rtr, ide, r0, dlcBits, dataBits];
    crc = can_crc15(core);
    crcBits = int2bits(crc, 15);
    bits = [core, crcBits, 1, 1, 1, ones(1,7), ones(1,3)];
end

function [ok, frame] = can_parse_frame_11bit(bits)
    ok = false; frame = struct('id',[],'dlc',[],'data',uint8([]));
    bits = bits(:).';
    if numel(bits) < 40, return; end
    idx = 1; sof = bits(idx); idx = idx+1;
    if sof ~= 0, return; end
    idBits = bits(idx:idx+10); idx = idx+11;
    rtr = bits(idx); ide = bits(idx+1); r0 = bits(idx+2); idx = idx+3;
    if rtr~=0||ide~=0, return; end
    dlcBits = bits(idx:idx+3); idx = idx+4;
    dlc = bits2int(dlcBits);
    if dlc<0||dlc>8, return; end
    nDataBits = dlc*8;
    if idx+nDataBits-1 > numel(bits), return; end
    dataBits = bits(idx:idx+nDataBits-1); idx = idx+nDataBits;
    if idx+14 > numel(bits), return; end
    crcRxBits = bits(idx:idx+14); idx = idx+15;
    core = [sof, idBits, 0, 0, 0, dlcBits, dataBits];
    crc = can_crc15(core);
    crcBits = int2bits(crc, 15);
    ok = isequal(crcBits, crcRxBits);
    data = uint8([]);
    for i=1:dlc, b=dataBits((i-1)*8+1:i*8); data(end+1)=uint8(bits2int(b)); end
    frame.id = bits2int(idBits); frame.dlc=dlc; frame.data=data;
end

function crc = can_crc15(bits)
    poly = uint16(hex2dec('4599')); reg  = uint16(0);
    for i = 1:numel(bits)
        bit = uint16(bits(i) ~= 0);
        msb = bitand(bitshift(reg, -14), uint16(1));
        fb  = bitxor(msb, bit);
        reg = bitand(bitshift(reg, 1), uint16(2^15 - 1));
        if fb ~= 0, reg = bitxor(reg, poly); end
    end
    crc = double(reg);
end

function bits = int2bits(val, nbits)
    val = uint32(val); bits = zeros(1, nbits);
    for i = 1:nbits, bits(i) = bitget(val, nbits - i + 1); end
end

function val = bits2int(bits)
    bits = bits(:).'; val = 0;
    for i = 1:numel(bits), val = bitshift(val, 1) + (bits(i) ~= 0); end
end