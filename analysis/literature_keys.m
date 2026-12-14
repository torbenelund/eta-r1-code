function keys = literature_keys(config)
%LITERATURE_KEYS Eta paper: the literature values of config/literature.json that the text quotes, as lit/... keys.
%   keys = literature_keys(config) writes each literature value with the number of decimals the text uses, e.g.
%   \atr{lit/callaghan2015/beta0} -> 0.268, and the quantities derived from literature values alone:
%     lit/rioux2016/eta/{min,max,range}  effective inversion efficiency after the short component has decayed,
%                                        1 + eta = (1 - w)(1 + eta0), for eta0 from the vendor value to 1
%     lit/sabati2013/ratio/{WM,CSF}      water content relative to GM
%     lit/pallidumR2star/excess/...      R2* of the pallidum minus cortex (see er1.io.literature)
%     lit/fastT1/...                     T1 of the fast recovery component at 3 T (Rioux, van Gelderen, Reynolds)
%     lit/boundRemain/...                remaining bound-pool magnetisation after an adiabatic pulse
%   Values that are combined with results of this study are derived in eta_keys.
%
%   Reads:  config/literature.json
%   Writes: tex/keys_literature.tex
%
%   See also er1.io.literature, eta_keys, collect_keys.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct = er1_setup()
end
literature = er1.io.literature(config);
K          = cell(0, 2);
    function put_num(key, values, decimals)
        K(end + 1, :) = {['lit/' key], er1.tex.num(values, decimals)};
    end
    function put_pair(key, values, decimals)                   % key/1, key/2 and key/range ("a--b")
        put_num([key '/1'], values(1), decimals);
        put_num([key '/2'], values(2), decimals);
        K(end + 1, :) = {['lit/' key '/range'], [K{end - 1, 2} '--' K{end, 2}]};
    end

put_num('vendorEta', literature.vendorEta.value, 2);
put_num('callaghan2015/beta0', literature.callaghan2015.beta0, 3);
put_pair('pallidumR2star/excess', literature.pallidumR2star.excess, 0);   % derived in er1.io.literature
vangelderen = literature.vangelderen2016;
put_num('vangelderen2016/satMP', vangelderen.satMP_pct, 0);
put_pair('vangelderen2016/minTI', vangelderen.minTI_ms, 0);
rioux = literature.rioux2016;
put_num('rioux2016/shortT1', rioux.shortT1_ms, 0);
put_num('rioux2016/shortWeight', rioux.shortWeight_pct, 0);
put_num('rioux2016/longT1', rioux.longT1_ms, 0);
put_num('rioux2016/mp2rageUnder', rioux.mp2rageUnder_ms, 0);
for tissue = {'WM', 'GM'}
    put_num(['yarnykh/mpf/' tissue{1}], literature.yarnykh.mpf_pct.(tissue{1}), 1);
end
sabatiWater = literature.sabati2013.water;
for tissue = {'WM', 'GM'}
    put_num(['sabati2013/water/' tissue{1}], sabatiWater.(tissue{1}), 2);
end
put_num('sabati2013/ratio/WM', sabatiWater.WM / sabatiWater.GM, 2);
put_num('sabati2013/ratio/CSF', sabatiWater.CSF / sabatiWater.GM, 2);

% derived: eta of WM once the short component has decayed, for eta0 between the vendor value and 1
eta0 = [literature.vendorEta.value 1];
put_pair('eta0', eta0, 2);
etaShortWeighted = (1 - rioux.shortWeight_pct / 100) * (1 + eta0) - 1;
put_pair('rioux2016/eta', etaShortWeighted, 2);
% fast recovery component at 3 T in vivo, and the remaining bound-pool magnetisation after an adiabatic pulse
reynolds = literature.reynolds2023;
% Rioux 2016, van Gelderen 2016, Reynolds 2023
put_pair('fastT1', [rioux.shortT1_ms max(vangelderen.fastT1_ms, reynolds.T1S_ms)], 0);
% van Gelderen 2016 (1 - S_MP), Rioux 2016 (S_r)
put_pair('boundRemain', [1 - vangelderen.satMP_pct / 100, rioux.boundRemain(2)], 2);

% Olsson 2025 (7 T, apparent inversion efficiency mapped with PS-MP4RAGE)
olsson = literature.olsson2025;
put_num('olsson2025/HS/a', olsson.HS.a, 3);
put_num('olsson2025/HS/negb', -olsson.HS.b, 3);
put_num('olsson2025/TRFOCI/a', olsson.TRFOCI.a, 3);
put_num('olsson2025/TRFOCI/negb', -olsson.TRFOCI.b, 3);
put_num('olsson2025/finv/WM', olsson.finv.WM, 2);
put_num('olsson2025/finv/GM', olsson.finv.GM, 2);
put_num('olsson2025/field', olsson.field_T, 0);
put_num('olsson2025/wmBias/fixed', -olsson.wmBias_pct.fixed, 0);
put_num('olsson2025/wmBias/model', -olsson.wmBias_pct.model, 0);
put_num('olsson2025/multiprot/spread', ...
    100 * (max(olsson.multiprot_WM_ms) - min(olsson.multiprot_WM_ms)) / min(olsson.multiprot_WM_ms), 1);
put_num('olsson2025/vendorOver', olsson.vendorOver_pct, 0);
% Assländer 2025 (MT and the T1 variability in the literature)
asslander = literature.asslander2025;
put_pair('asslander2025/wmT1', asslander.wmT1_s, 1);
% Reynolds 2023 (in vivo WM at 3 T, adiabatic inversion, biexponential fit)
put_num('reynolds2023/aL', reynolds.aL, 3);
put_num('reynolds2023/eta', reynolds.aL - 1, 2);
put_num('reynolds2023/T1L', reynolds.T1L_s, 3);
put_num('reynolds2023/T1S', reynolds.T1S_ms, 0);
put_num('reynolds2023/T1sat', reynolds.T1sat_s, 3);
put_num('reynolds2023/field', reynolds.field_T, 0);

er1.tex.write_keys(fullfile(config.work, 'tex', 'keys_literature.tex'), K, 'literature_keys');
keys = K;
end
