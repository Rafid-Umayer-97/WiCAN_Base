%% WiCAN Plot: N-node Contention Success
% Generates: Probability that the lowest ID wins arbitration vs SNR.
% Varies N (number of contending nodes) = [2, 3, 5, 10].
clear; close all; clc;
rng(7);

%% ----------------------- Base parameters --------------------------------
p0.Fs   = 2.4e6;          % sample rate (Hz)
p0.Nspb = 10;             % samples per bit
p0.Rb   = p0.Fs / p0.Nspb;
p0.f0   = 400e3;          % Default (overridden below for orthogonality)
p0.f1   = 800e3;          
p0.A0   = 1.0;
p0.A1   = 0.85;
p0.idleBits = 18;

%% ----------------------- Simulation Loop --------------------------------
SNRsN = 0:3:24;
Nlist = [2 3 5 10];
nTrialsN = 600;
dlcN = 8;

% --- IMPORTANT overrides for N-node correctness ---
pN = p0;
pN.idleBits   = 0;
pN.Nspb       = 10;
pN.Rb         = pN.Fs / pN.Nspb;
pN.f0         = 2*pN.Rb;     % orthogonal over one bit (integer cycles)
pN.f1         = 3*pN.Rb;
pN.useWindow  = false;       % rectangular window preserves orthogonality best
pN.tauFactor  = 7.0;         % dominant-detection threshold factor
pN.nodeCFOHz  = 2000;        % +/- 2 kHz per node to avoid coherent cancellation

IDSPAN = 64;                 % clustered IDs => longer shared prefix => harder arbitration
PwinLowest = zeros(numel(Nlist), numel(SNRsN));

fprintf('Running N-Node Contention Simulation...\n');

for ni = 1:numel(Nlist)
    N = Nlist(ni);
    fprintf('  Processing N = %d Nodes...\n', N);
    for si = 1:numel(SNRsN)
        snrdb = SNRsN(si);
        correct = 0;
        for tr = 1:nTrialsN
            % Generate IDs close to each other to force deep arbitration
            ids = sample_ids_clustered(N, IDSPAN);    
            truthWinner = argmin(ids);
            
            % Build frames for all nodes
            bitsCell = cell(1,N);
            for k = 1:N
                payload = uint8(randi([0 255], 1, dlcN));
                bitsCell{k} = can_build_frame_11bit(ids(k), payload);
            end
            
            % Run N-node simulation
            s = wican_sim_n_nodes(bitsCell, pN, snrdb);
            
            % Check if the physical layer resolved to the correct lowest ID
            correct = correct + (s.winner_hat == truthWinner);
        end
        PwinLowest(ni, si) = correct / nTrialsN;
    end
end

%% ----------------------- Plotting ---------------------------------------
f7 = figure('Name','N-node Contention','Color','w','Units','inches','Position',[0 0 5 4]);
hold on;
markers = {'o', 's', '^', 'd', 'v'};

for ni = 1:numel(Nlist)
    mk = markers{mod(ni-1, numel(markers))+1};
    plot(SNRsN, PwinLowest(ni,:), [mk '-'], 'LineWidth', 1.5, 'MarkerSize', 6, ...
        'DisplayName', sprintf('N=%d Nodes', Nlist(ni)));
end

grid on; box on;
ylim([0 1.02]);
xlabel('SNR (dB)'); ylabel('Probability (Lowest ID Wins)');
% title('WiCAN: Contention Success vs SNR'); 
lgd = legend('Location','southeast');
set(lgd, 'FontSize', 12);
set(gca, 'FontSize', 16, 'FontName', 'Times New Roman');

exportgraphics(f7, 'WiCAN_N_Node_Contention.pdf', 'ContentType', 'vector');
fprintf('Done. Saved to WiCAN_N_Node_Contention.pdf\n');

%% ============================= LOCAL FUNCTIONS ==========================

function s = wican_sim_n_nodes(bitsCell, p, SNRdB)
% Correct N-node arbitration model:
%   - Bus bit uses DOMINANT detection at f0 via threshold (NOT E0 vs E1)
%   - Optional per-node CFO prevents artificial coherent cancellation floors
    Nnodes = numel(bitsCell);
    Ls = cellfun(@numel, bitsCell);
    Lmax = max(Ls);
    N  = p.Nspb;
    Fs = p.Fs;
    busBits_hat = ones(1, Lmax);
    active = true(1, Nnodes);
    winner_hat = 0;
    t = (0:N-1).'/Fs;
    
    % Window
    if isfield(p,'useWindow') && ~p.useWindow
        win = ones(N,1);
    else
        win = 0.5 - 0.5*cos(2*pi*(0:N-1)'/(N-1));  % Hann
    end
    Swin = sum(win.^2);
    
    lo0 = exp(-1j*2*pi*p.f0*t);
    lo1 = exp(-1j*2*pi*p.f1*t); % kept for symmetry, though detection uses E0 only
    
    Pnom = 0.5*(p.A0^2 + p.A1^2);
    sigma2 = Pnom / (10^(SNRdB/10));
    noise = @(N) sqrt(sigma2/2)*(randn(N,1)+1j*randn(N,1));
    
    % Dominant detection threshold
    if ~isfield(p,'tauFactor'), p.tauFactor = 7.0; end
    tau0 = p.tauFactor * sigma2 * Swin;
    
    % Small per-node CFO to avoid coherent cancellation artifacts
    if ~isfield(p,'nodeCFOHz'), p.nodeCFOHz = 0; end
    df = (2*rand(1,Nnodes)-1) * p.nodeCFOHz; 

    for k = 1:Lmax
        y = complex(zeros(N,1));
        % Sum all active nodes through independent Rayleigh channels
        for j = 1:Nnodes
            if ~active(j), continue; end
            if k > Ls(j), continue; end
            b = bitsCell{j}(k);
            % Node waveform with node-specific CFO
            xj = tone_for_bit_cx_node(b, p, t, df(j));
            
            % Rayleigh Fading
            hj = (randn + 1j*randn)/sqrt(2);
            y = y + hj*xj;
        end
        y = y + noise(N);
        
        ys = y .* win;
        z0 = sum(ys .* lo0);
        E0 = abs(z0)^2;
        
        % ===== BUS BIT DECISION: dominant detection only =====
        if E0 >= tau0
            bhat = 0;
        else
            bhat = 1;
        end
        busBits_hat(k) = bhat;
        
        % Arbitration: any node sending 1 while bus is 0 loses
        for j = 1:Nnodes
            if ~active(j), continue; end
            if k > Ls(j), continue; end
            bj = bitsCell{j}(k);
            if (bj == 1) && (bhat == 0)
                active(j) = false;
            end
        end
        
        % Winner if exactly one remains active and still has bits
        stillTx = false(1,Nnodes);
        for j = 1:Nnodes
            stillTx(j) = active(j) && (k <= Ls(j));
        end
        if winner_hat == 0 && sum(stillTx) == 1
            winner_hat = find(stillTx, 1, 'first');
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

function ids = sample_ids_clustered(N, span)
% Generate N unique 11-bit IDs within a small window (harder arbitration).
    if span < N, span = N; end
    base = randi([0, 2047-span]);
    offs = randperm(span, N) - 1;
    ids  = base + offs;
end

function idx = argmin(x)
    [~, idx] = min(x);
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