% plotmaker_benchmark_ntt_intt_overview_calls.m
%
% liest die benchmark csv (n-sweep, aus benchmark_ntt_dilithium_merged.cpp)
% ein und baut daraus für ein festes n_fest die break-even kurve: kosten
% einer ntt-basierten multiplikation a*b im vergleich zur klassischen
% schulbuch multiplikation, abhängig von der anzahl wiederholter
% multiplikationen mit demselben a (num_calls). num_calls ist hier rein
% rechnerisch, keine echte messung - das setup wird einmal bezahlt und
% über alle num_calls verteilt, nur ptw und intt laufen jedes mal neu:
%
%   amortisiert(methode) = psi_inverse_setup + n_inverse_setup
%                         + [montgomery kram, falls montgomery]
%                         + [ntt_setup + intt_setup, falls pretwiddle]
%                         + ntt_mean_ns_per_call
%
%   zeit_pro_mult(num_calls) = amortisiert(methode) / num_calls
%                             + ptw_mean_ns_per_call + intt_mean_ns_per_call
%
% referenzlinie naive multiplikation ist konstant über num_calls.

%Für schöne Schrift im Latex-pdf am ende
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesFontSize', 11);

clear; clc; close all;

n_fest = 256;  % feste größe für den plot

% quelle csv, bei bedarf mehrere einträge für mehrere testläufe
dateien = { ...
    struct('datei', '/MATLAB Drive/BA_Server_Kommunikation/benchmark_overview_all_server_2808.csv') ...
};

% stützstellen für num_calls, rein rechnerisch, kann beliebig verfeinert werden
num_calls_values = [1, 2, 3, 4, 5, 7, 10, 15, 30, 50, 100, 250, 500, 1000, 3000, 10000, 30000, 100000];

% alle 9 methoden mit label und marker fürs plotten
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
    alle_daten{i} = readtable(dateien{i}.datei, 'TreatAsMissing', 'NA');
end

% die eigentliche break-even abbildung
figure('Name', 'fig_calls_breakeven');
hold on;
legenden_eintraege = {};  % sammelt die legendentexte, statisch vorab geht nicht wegen der schleifen

for i = 1:numel(dateien)
    T = alle_daten{i};
    T = T(T.n == n_fest, :);   % aus dem n-sweep nur die zeilen für n_fest rausfiltern
    stil = linienstile{mod(i - 1, numel(linienstile)) + 1};

    for m = 1:numel(methoden)
        spalte = methoden{m}.spalte;
        zeile = T(strcmp(T.method, spalte), :);
        if isempty(zeile)
            warning('Methode "%s" bei n=%d nicht gefunden (%s) - wird uebersprungen.', spalte, n_fest, dateien{i}.label);
            continue;
        end

        % nur montgomery methoden brauchen den montgomery setup anteil
        uses_mont = zeile.uses_montgomery(1) == 1;

        mont_anteil = 0;
        if uses_mont
            mont_anteil = zeile.montgomery_common_setup_median_ns + zeile.psi_bar_setup_median_ns ...
                        + zeile.psi_inverse_bar_setup_median_ns + zeile.n_inverse_bar_setup_median_ns;
        end

        % tier h = methodenspezifische twiddle tabelle, nur bei pretwiddle methoden vorhanden
        tier_h = 0;
        if ~isnan(zeile.ntt_setup_median_ns)
            tier_h = tier_h + zeile.ntt_setup_median_ns;
        end
        if ~isnan(zeile.intt_setup_median_ns)
            tier_h = tier_h + zeile.intt_setup_median_ns;
        end

        % das ganze setup, wird EINMAL bezahlt für a und dann über num_calls verteilt
        amortisiert = zeile.psi_inverse_setup_median_ns + zeile.n_inverse_setup_median_ns ...
                    + mont_anteil + tier_h + zeile.ntt_mean_ns_per_call;

        % ptw und intt fallen dagegen bei jeder einzelnen multiplikation neu an
        zeit_pro_mult = amortisiert ./ num_calls_values + zeile.ptw_mean_ns_per_call + zeile.intt_mean_ns_per_call;

        loglog(num_calls_values, zeit_pro_mult, [stil methoden{m}.marker], ...
            'Color', farben(m, :), 'LineWidth', 1.5, 'MarkerSize', 5);
        legenden_eintraege{end + 1} = methoden{m}.label; %#ok<AGROW>
    end

    % referenz: naive multiplikation bei n_fest, konstant über num_calls
    naive_zeile = T(strcmp(T.method, 'naive'), :); % naive_mult ist methodenunabhängig, jede zeile hat den gleichen wert
    naive_werte = repmat(naive_zeile.naive_mult_mean_ns_per_call, size(num_calls_values));
    loglog(num_calls_values, naive_werte, [stil 'x'], ...
        'Color', [0.3 0.3 0.3], 'LineWidth', 2, 'MarkerSize', 6);
    legenden_eintraege{end + 1} = methoden{m}.label;
end

% achsen und legende
xlabel('Anzahl wiederholter Multiplikationen mit demselben $a$, log-Skala');
ylabel('Zeit pro Multiplikation [ns], log-Skala (rekonstruiert)');
legend(legenden_eintraege, 'Location', 'northeast');
grid on;
set(gca, 'XScale', 'log', 'YScale', 'log');
hold off;