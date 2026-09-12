%%
% plotmaker_benchmark_ntt_intt_overview.m
%
% liest die benchmark csv ein und macht 2 log-log abbildungen (ntt und
% intt übersicht, alle 9 methoden). gemessen wird nur der warme fall
% (tabelle schon gebaut) plus die setup-tiers einzeln, die kalte kurve
% (tabelle wird bei jedem aufruf neu gebaut) wird daraus rekonstruiert:
%
%   kalt_ntt  = [montgomery_common + psi_bar_setup            falls montgomery]
%             + [ntt_setup (methodenspez. twiddle tabelle)    falls pretwiddle]
%             + ntt_mean_ns_per_call
%
%   kalt_intt = psi_inverse_setup + n_inverse_setup
%             + [montgomery_common + psi_inverse_bar_setup + n_inverse_bar_setup   falls montgomery]
%             + [intt_setup (methodenspez. twiddle tabelle)   falls pretwiddle]
%             + intt_mean_ns_per_call
%
% psi_setup fehlt absichtlich, psi wird einmal vor der ganzen messung
% berechnet und nie pro aufruf neu.

%Für schöne Schrift im Latex-pdf am ende
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesFontSize', 11);

clear; clc; close all;

% quelle csv
dateien = { ...
    struct('datei', '/MATLAB Drive/BA_Server_Kommunikation/benchmark_overview_all_server_2808.csv') ...
};

% zeile löschen = methode wird überall weggelassen
methoden = { ...
    struct('spalte', 'naive',                                        'label', 'naiv',                                                     'marker', 'o'), ...
    struct('spalte', 'montgomery',                                    'label', 'montgomery',                                                'marker', 's'), ...
    struct('spalte', 'butterfly_naive',                               'label', 'butterfly (naiv)',                                          'marker', '^'), ...
    struct('spalte', 'butterfly_naive_pretwiddle',                    'label', 'butterfly (naiv) + pretwiddle',                              'marker', 'v'), ...
    struct('spalte', 'butterfly_montgomery',                          'label', 'butterfly + montgomery',                                    'marker', 'd'), ...
    struct('spalte', 'butterfly_montgomery_pretwiddle',                'label', 'butterfly + montgomery + pretwiddle',                        'marker', 'p'), ...
    struct('spalte', 'butterfly_montgomery_inplace',                   'label', 'butterfly + montgomery (inplace)',                           'marker', 'h'), ...
    struct('spalte', 'butterfly_montgomery_inplace_pretwiddle',        'label', 'butterfly + montgomery (inplace) + pretwiddle',                'marker', '>'), ...
    struct('spalte', 'butterfly_montgomery_inplace_pretwiddle_BONO',   'label', 'butterfly + montgomery (inplace) + pretwiddle + BO/NO',        'marker', '<') ...
};
farben = lines(numel(methoden));  % feste farbe pro methode
linienstile = {'-', '--', ':', '-.'};  % linienstil pro datei, falls mehrere

% csv(s) einlesen
alle_daten = cell(numel(dateien), 1);
for i = 1:numel(dateien)
    % NA steht für übersprungene O(n^2) methoden bei großem n
    alle_daten{i} = readtable(dateien{i}.datei, 'TreatAsMissing', 'NA');
end

% kalt-kurven vorab berechnen, plot_richtung() unten kriegt nur fertige
% (n, kalt_ntt, kalt_intt) tabellen
rekonstruiert = cell(numel(dateien), 1);
for i = 1:numel(dateien)
    T = alle_daten{i};
    pro_methode = struct();
    for m = 1:numel(methoden)
        spalte = methoden{m}.spalte;
        Tm = T(strcmp(T.method, spalte), :);
        Tm = sortrows(Tm, 'n');  % nach n sortieren, sonst zickzack im plot

        % nur montgomery methoden brauchen den montgomery setup anteil
        uses_mont = ~isempty(Tm) && Tm.uses_montgomery(1) == 1;

        % tier h, methodenspezifische twiddle tabelle, 0 falls nicht da
        tier_h_ntt  = Tm.ntt_setup_median_ns;  tier_h_ntt(isnan(tier_h_ntt))   = 0;
        tier_h_intt = Tm.intt_setup_median_ns; tier_h_intt(isnan(tier_h_intt)) = 0;

        if uses_mont
            mont_common   = Tm.montgomery_common_setup_median_ns;
            psi_bar_s     = Tm.psi_bar_setup_median_ns;
            psi_inv_bar_s = Tm.psi_inverse_bar_setup_median_ns;
            n_inv_bar_s   = Tm.n_inverse_bar_setup_median_ns;
        else
            mont_common = 0; psi_bar_s = 0; psi_inv_bar_s = 0; n_inv_bar_s = 0;
        end

        % formel von oben, einmal für ntt und einmal für intt zusammengebaut
        kalt_ntt  = mont_common + psi_bar_s + tier_h_ntt + Tm.ntt_mean_ns_per_call;
        kalt_intt = Tm.psi_inverse_setup_median_ns + Tm.n_inverse_setup_median_ns ...
                    + mont_common + psi_inv_bar_s + n_inv_bar_s + tier_h_intt + Tm.intt_mean_ns_per_call;

        pro_methode.(spalte) = struct('n', Tm.n, 'kalt_ntt', kalt_ntt, 'kalt_intt', kalt_intt);
    end
    rekonstruiert{i} = pro_methode;
end

% einmal für ntt, einmal für intt plotten
plot_richtung(rekonstruiert, dateien, methoden, farben, linienstile, ...
    'kalt_ntt', 'fig_overview_ntt_loglog');

plot_richtung(rekonstruiert, dateien, methoden, farben, linienstile, ...
    'kalt_intt', 'fig_overview_intt_loglog');

% lokale funktion, damit ntt und intt plot nicht doppelt im code stehen
function plot_richtung(rekonstruiert, dateien, methoden, farben, linienstile, feld, titel_text)
    figure('Name', titel_text);
    hold on;
    legenden_eintraege = {};  % text pro linie, für die legende

    for i = 1:numel(dateien)
        stil = linienstile{mod(i - 1, numel(linienstile)) + 1};
        pro_methode = rekonstruiert{i};

        for m = 1:numel(methoden)
            spalte = methoden{m}.spalte;
            daten = pro_methode.(spalte);

            % eine linie pro methode
            loglog(daten.n, daten.(feld), [stil methoden{m}.marker], ...
                'Color', farben(m, :), 'LineWidth', 1.5, 'MarkerSize', 5);
            legenden_eintraege{end + 1} = methoden{m}.label; %#ok<AGROW>
        end
    end

    % achsen, titel, legende
    xlabel('$n$ (Gr\"{o}sse des Polynoms), log-Skala');
    ylabel('Zeit pro Aufruf [ns], log-Skala (rekonstruiert: Setup + warme Kosten)');
    legend(legenden_eintraege, 'Location', 'northwest');
    grid on;
    set(gca, 'XScale', 'log', 'YScale', 'log');
    hold off;
end