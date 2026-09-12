% plotmaker_benchmark_pretwiddle_amortized.m
%
% liest die benchmark_pretwiddle_amortized csv ein und macht für ntt und
% intt jeweils 2 plots (linear zoom auf kleine N für den break-even punkt,
% und log-log über den ganzen bereich für den trend). werte in der csv
% sind ns PRO KETTE, nicht pro einzelaufruf.

%Für schöne Schrift im Latex-pdf am ende
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesFontSize', 11);

clear; clc; close all;

% welche csv(s) geplottet werden, mit anzeigename
dateien = { ...
    struct('datei', '/MATLAB Drive/BA_Server_Kommunikation/benchmark_pretwiddle_amortized_server_2808.csv') ...
};

% grenze für den zoom plot
N_zoom_grenze = 20;

% methoden die geplottet werden, spalte muss zum csv-spalten präfix
% passen (z.b. ntt_warm -> ntt_warm_mean_ns_per_chain, ...std_...).
% zeile löschen = methode fliegt überall raus (plot + legende).
% aufgeteilt in ntt/intt gruppe, jede gruppe kriegt ihre eigenen 2
% abbildungen, siehe plot_zwei_abbildungen() unten
methoden_ntt = { ...
    struct('spalte', 'ntt_none', 'label', 'NTT ohne Pretwiddle',   'marker', 'o'), ...
    struct('spalte', 'ntt_cold', 'label', 'NTT Pretwiddle (kalt)', 'marker', 's'), ...
    struct('spalte', 'ntt_warm', 'label', 'NTT Pretwiddle (warm)', 'marker', '^') ...
};
methoden_intt = { ...
    struct('spalte', 'intt_none', 'label', 'INTT ohne Pretwiddle',   'marker', 'o'), ...
    struct('spalte', 'intt_cold', 'label', 'INTT Pretwiddle (kalt)', 'marker', 's'), ...
    struct('spalte', 'intt_warm', 'label', 'INTT Pretwiddle (warm)', 'marker', '^') ...
};

% linienstil pro datei, nur relevant bei mehreren csvs, sonst immer '-'
linienstile = {'-', '--', ':', '-.'};


% daten einlesen
alle_daten = cell(numel(dateien), 1);
for i = 1:numel(dateien)
    T = readtable(dateien{i}.datei);
    T(end, :) = [];  % letzten datenpunkt ignorieren, oft ausreißer bei großem N
    alle_daten{i} = T;
end

% für ntt und intt jeweils die 2 abbildungen erzeugen, funktion unten
plot_zwei_abbildungen(alle_daten, dateien, methoden_ntt, 'NTT', N_zoom_grenze, linienstile);
plot_zwei_abbildungen(alle_daten, dateien, methoden_intt, 'INTT', N_zoom_grenze, linienstile);


% ============================================================================
% lokale funktion, macht die 2 abbildungen für eine methodengruppe (ntt
% oder intt), damit der plot code nicht doppelt existiert
% ==========================================================================
function plot_zwei_abbildungen(alle_daten, dateien, methoden, gruppenname, N_zoom_grenze, linienstile)

farben = lines(numel(methoden)); % feste farbe pro methode, nicht pro datei

% --- abbildung: linear, zoom auf kleine N, break even punkt ---
figure('Name', 'fig_pretwiddle_ntt_linear');
hold on;
legenden_eintraege = {};  % legendentexte sammeln wir hier, statt sie hart zu schreiben

for i = 1:numel(dateien)
    T = alle_daten{i};
    maske = T.N <= N_zoom_grenze;
    stil = linienstile{mod(i - 1, numel(linienstile)) + 1};

    for m = 1:numel(methoden)
        spalte = methoden{m}.spalte;
        % dynamischer feldzugriff, baut spaltenname als string zusammen
        mean_werte = T.([spalte '_mean_ns_per_chain'])(maske);

        plot(T.N(maske), mean_werte, ...
            [stil methoden{m}.marker], 'Color', farben(m, :), ...
            'LineWidth', 1.5, 'MarkerSize', 4);
        legenden_eintraege{end + 1} = methoden{m}.label; %#ok<AGROW>
    end
end

xlabel(sprintf('$N$ (Anzahl %s-Aufrufe in der Kette)', gruppenname));
ylabel('Zeit pro Kette [ns] (Mittelwert)');
legend(legenden_eintraege, 'Location', 'northwest');
grid on;
hold off;


% --- abbildung: log-log, ganzer N bereich ---
figure('Name', 'fig_pretwiddle_ntt_loglog');
hold on;
legenden_eintraege2 = {};

for i = 1:numel(dateien)
    T = alle_daten{i};
    stil = linienstile{mod(i - 1, numel(linienstile)) + 1};

    for m = 1:numel(methoden)
        spalte = methoden{m}.spalte;
        mean_werte = T.([spalte '_mean_ns_per_chain']);  % hier ohne fehlerbalken, würde eh zu voll

        loglog(T.N, mean_werte, [stil methoden{m}.marker], ...
            'Color', farben(m, :), 'LineWidth', 1.5, 'MarkerSize', 4);
        legenden_eintraege2{end + 1} = methoden{m}.label; %#ok<AGROW>
    end
end

xlabel(sprintf('$N$ (Anzahl %s-Aufrufe in der Kette), log-Skala', gruppenname));
ylabel('Zeit pro Kette [ns], log-Skala');
legend(legenden_eintraege2, 'Location', 'northwest');
grid on;
hold off;

end