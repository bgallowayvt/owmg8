%% initialize
clc;
clear;
rho = 1025;
g = 9.81;

%% import local data
datalocal = readtable('fulldata.txt',"VariableNamingRule",'preserve');
datalocal.date = datetime(datalocal.("#YY"), datalocal.MM, datalocal.DD,"Format","uuuu-MM-dd");
datalocal(datalocal.WVHT==99,:) = [];
datalocal(datalocal.APD==99,:) = [];
datalocal(datalocal.DPD==99,:) = [];
datalocal.m0 = ((datalocal.WVHT).^2)./16;
datalocal.T_e = 1.205.*datalocal.APD;
datalocal.Jbar = ((rho.*g.^2)./(64*pi)).*(datalocal.WVHT.^2).*datalocal.T_e;

%% import oceanic data
% dataoceanic = readtable('oceanicdata.csv','VariableNamingRule','preserve');
dataoceanic = readtable('detailfulldata.csv','VariableNamingRule','preserve');

%% plot S(sigma)
figure(Name="Spectra");
sigma = linspace(0.05, 3.0, 500);
WVHTavg = mean(datalocal.WVHT);
APDavg = mean(datalocal.APD);
T_eavg = mean(datalocal.T_e);
Jbaravg = mean(datalocal.Jbar);
S = @(sigma) ((123.8.*(WVHTavg).^2)./((APDavg).^4.*sigma.^5)).*exp(-(493.5)./((APDavg .* sigma).^4));
plot(sigma, S(sigma),LineWidth=2)
xlabel('Frequency [rad/s]')
ylabel('Wave Spectra [m^2 s/rad]')
title('Bretschneider Wave Spectra over All Time')
grid on

%% power over time
figure(Name="Yearly Avg Jbar");
tt = timetable(datalocal.date, datalocal.Jbar);
yearlyttJbar = retime(tt,'yearly','mean');
plot(yearlyttJbar.Time, yearlyttJbar.Var1, LineWidth=0.5, Marker='o', DisplayName='Unsmoothed Data')
hold on
% smoothed = smoothdata(yearlyttJbar.Var1, 'gaussian', 10);
% plot(yearlyttJbar.Time, smoothed,LineWidth=2, DisplayName='Smoothed
% Data') % unhide if you want smoothed data
hold off
xlabel('Date')
ylabel('Average $\bar{J}$ [W/m]','Interpreter','latex')
title('Yearly Mean Wave Power')
grid on
% legend % also unhide if you want smoothed data

%% power probability monthly average
edges = 10.^(0:0.1:7);
histogram(datalocal.Jbar,edges,'Normalization','pdf')
set(gca,"XScale","Log")

%% power by month
figure(Name="Jbar by Month");
m = month(datalocal.date);
[G, monthNum] = findgroups(m);
avgByMonth = splitapply(@mean, datalocal.Jbar, G);
bar(monthNum, avgByMonth)
xticks(1:12)
xticklabels(["Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec"])
xlabel('Calendar Month')
ylabel('Average $\bar{J}$ [W/m]','Interpreter','latex')
title('Average $\bar{J}$ by Month', 'Interpreter', 'latex')
grid on

%% joint probability distribution
figure(Name="Joint Probability Distrubution")
h = histogram2(datalocal.APD, datalocal.WVHT,'Normalization','probability',DisplayStyle='tile',ShowEmptyBins='on',BinWidth=0.2);
colorbar;
xlabel('Average Period [s]')
ylabel('Significant Wave Height [m]')
ylim([0,5])
xlim([0,13])
title("Joint Probability Distribution")

%% wave energy vs storms by year
figure(Name="Atlantic Cyclone Energy vs Wave Power");
tt = timetable(datalocal.date, datalocal.Jbar);
yearlyttJbar = retime(tt, 'yearly', 'mean');
yearlyTable = table(year(yearlyttJbar.Time), yearlyttJbar.Var1, ...
    'VariableNames', {'Year', 'Jbar_YearlyMean'});
oceanicSub = table(dataoceanic.Year, dataoceanic.Accumulated_Cyclone_Energy, ...
    'VariableNames', {'Year', 'ACE'});
merged = innerjoin(yearlyTable, oceanicSub, 'Keys', 'Year');
scatter(merged.ACE, merged.Jbar_YearlyMean, 'filled');
xlabel("N. Atlantic Accumulated Cyclone Energy");
ylabel("Average Wave Power [W/m]");
title("N. Atlantic Cyclone Energy vs Average Power");
grid on;