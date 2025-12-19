%% WiCAN Plot 4: CFO sensitivity (FER vs CFO at fixed SNR)
clear; close all; clc;
rng(7);

%% ----------------------- Base parameters --------------------------------
p0.Fs   = 2.4e6;          
p0.Nspb = 10;             
p0.Rb   = p0.Fs / p0.Nspb;
p0.f0 = 400e3;            
p0.f1 = 800e3;            
p0.A0 = 1.0;
p0.A1 = 0.85;
p0.gamma = 0.90;
p0.useRayleigh = true;    
p0.idleBits    = 18;      
id_node1 = hex2dec('156');
id_node2 = hex2dec('155');

%% ----------------------- Simulation Loop --------------------------------
snrFix = 40;
CFOs = 0:5e3:80e3;     % Hz
nTrials6 = 600;
dlc6 = 8;
p = p0;
p.Nspb = 10; p.Rb = p.Fs/p.Nspb;
FER_CFO = zeros(size(CFOs));

fprintf('Running CFO Sensitivity Simulation (SNR=%d dB)...\n', snrFix);
for ci = 1:numel(CFOs)
    imp = struct();
    imp.cfoHz = CFOs(ci);
    imp.phaseNoiseStd = 0;  
    fprintf('  Processing CFO = %.1f kHz...\n', imp.cfoHz/1e3);
    FER_CFO(ci) = eval_fer_with_impairments(p, snrFix, nTrials6, id_node1, id_node2, dlc6, imp);
end

%% ----------------------- Plotting ---------------------------------------
f6 = figure('Name','FER vs CFO','Color','w','Units','inches','Position',[0 0 5 4]);
semilogy(CFOs/1e3, max(FER_CFO, 1e-6), 's-', 'LineWidth', 1.5, 'MarkerSize', 6, 'Color', 'r');
grid on; box on;
xlabel('CFO (kHz)'); ylabel('Frame Error Rate (FER)');
set(gca, 'FontSize', 16, 'FontName', 'Times New Roman');

exportgraphics(f6, 'WiCAN_4_CFO_Sensitivity.pdf', 'ContentType', 'vector');
fprintf('Done. Saved to WiCAN_4_CFO_Sensitivity.pdf\n');

%% ============================= LOCAL FUNCTIONS ==========================

function FER = eval_fer_with_impairments(p, SNRdB, nTrials, id1, id2, dlc, imp)
    frmErr = 0; frmTot = 0;
    [wTruth, ~] = arbitration_truth(id1, id2, p.idleBits);
    for tr = 1:nTrials
        d1 = uint8(randi([0 255], 1, dlc));
        d2 = uint8(randi([0 255], 1, dlc));
        b1 = can_build_frame_11bit(id1, d1);
        b2 = can_build_frame_11bit(id2, d2);
        b1full = [ones(1,p.idleBits), b1];
        b2full = [ones(1,p.idleBits), b2];
        s = wican_sim_two_nodes(b1full, b2full, p, SNRdB, imp);
        ref = b2; if wTruth==1, ref = b1; end
        bhat_frame = s.busBits_hat(p.idleBits+1 : min(end, p.idleBits+numel(ref)));
        [okf, ~] = can_parse_frame_11bit(bhat_frame);
        frmTot = frmTot + 1;
        if ~okf, frmErr = frmErr + 1; end
    end
    FER = frmErr / max(frmTot,1);
end

% --- CORE SIM (Identical copy) ---
function sim = wican_sim_two_nodes(bits1, bits2, p, SNRdB, imp)
    if nargin < 5 || isempty(imp)
        imp = struct('cfoHz',0,'phaseNoiseStd',0);
    end
    if ~isfield(imp,'cfoHz'), imp.cfoHz = 0; end
    if ~isfield(imp,'phaseNoiseStd'), imp.phaseNoiseStd = 0; end
    N  = p.Nspb;
    Fs = p.Fs;
    L1 = numel(bits1);
    L2 = numel(bits2);
    Lmax = max(L1, L2);
    node1_drive = NaN(1, Lmax);
    node2_drive = NaN(1, Lmax);
    busBits_hat = ones(1, Lmax);
    E0 = zeros(1, Lmax);
    E1 = zeros(1, Lmax);
    active1 = true; active2 = true;
    lost1 = false;  lost2 = false;
    winner_hat = 0;
    lossBitIdx_hat = NaN;
    t = (0:N-1).'/Fs;
    win = 0.5 - 0.5*cos(2*pi*(0:N-1)'/(N-1));
    lo0 = exp(-1j*2*pi*p.f0*t);
    lo1 = exp(-1j*2*pi*p.f1*t);
    Pnom = 0.5*(p.A0^2 + p.A1^2);
    sigma2 = Pnom / (10^(SNRdB/10));
    noise = @(N) sqrt(sigma2/2)*(randn(N,1)+1j*randn(N,1));
    for k = 1:Lmax
        has1 = (k <= L1);
        has2 = (k <= L2);
        b1 = 1; b2 = 1;
        if has1, b1 = bits1(k); end
        if has2, b2 = bits2(k); end
        x1 = complex(zeros(N,1));
        x2 = complex(zeros(N,1));
        if active1 && has1
            node1_drive(k) = b1;
            x1 = tone_for_bit_cx(b1, p, t);
        end
        if active2 && has2
            node2_drive(k) = b2;
            x2 = tone_for_bit_cx(b2, p, t);
        end
        x = x1 + x2;
        if p.useRayleigh, h = (randn + 1j*randn)/sqrt(2); else, h = 1; end
        y = h*x + noise(N);
        if imp.cfoHz ~= 0
            n0 = (k-1)*N;
            nabs = (n0:(n0+N-1)).';
            y = y .* exp(1j*2*pi*imp.cfoHz*nabs/Fs);
        end
        if imp.phaseNoiseStd > 0
            dphi = imp.phaseNoiseStd * randn(N,1);
            phi  = cumsum(dphi);
            y = y .* exp(1j*phi);
        end
        ys = y .* win;
        z0 = sum(ys .* lo0);
        z1 = sum(ys .* lo1);
        E0(k) = abs(z0)^2;
        E1(k) = abs(z1)^2;
        if E0(k) >= p.gamma * E1(k), bhat = 0; else, bhat = 1; end
        busBits_hat(k) = bhat;
        if active1 && has1 && ~lost1 && (b1==1) && (bhat==0)
            lost1 = true; active1 = false;
            if isnan(lossBitIdx_hat), lossBitIdx_hat = k; end
        end
        if active2 && has2 && ~lost2 && (b2==1) && (bhat==0)
            lost2 = true; active2 = false;
            if isnan(lossBitIdx_hat), lossBitIdx_hat = k; end
        end
        if winner_hat==0
            if active1 && ~active2, winner_hat = 1; elseif active2 && ~active1, winner_hat = 2; end
        end
    end
    sim.node1_drive = node1_drive; sim.node2_drive = node2_drive;
    sim.busBits_hat = busBits_hat; sim.winner_hat = winner_hat;
    sim.lossBitIdx_hat = lossBitIdx_hat;
end

function x = tone_for_bit_cx(b, p, t)
    phi = 2*pi*rand;
    if b==0, x = p.A0 * exp(1j*(2*pi*p.f0*t + phi));
    else,    x = p.A1 * exp(1j*(2*pi*p.f1*t + phi)); end
end

function [winnerTruth, lossTruth] = arbitration_truth(id1, id2, idleBits)
    if id1 < id2, winnerTruth = 1; elseif id2 < id1, winnerTruth = 2; else, winnerTruth = 0; end
    idb1 = int2bits(id1,11); idb2 = int2bits(id2,11);
    d = find(idb1 ~= idb2, 1, 'first');
    if isempty(d), lossTruth = NaN; else, lossTruth = idleBits + 1 + d; end
end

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