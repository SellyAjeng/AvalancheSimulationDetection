using System;
using System.Collections.Generic;
using System.Windows.Forms;
using System.Windows.Forms.DataVisualization.Charting;
using MathNet.Numerics.IntegralTransforms;
using System.Numerics;
using System.Linq;

namespace AvalancheDetection
{
    // Pastikan Form1 dideklarasikan sebagai partial class agar dapat digabung dengan Form1.Designer.cs
    public partial class Form1 : Form
    {
        // --- Buffers time-domain ---
        List<double> depthData = new List<double>();
        List<double> tempData = new List<double>();
        List<double> presData = new List<double>();
        List<double> vibraData = new List<double>();
        List<double> acceX = new List<double>();
        List<double> acceY = new List<double>();
        List<double> acceZ = new List<double>();

        // --- Sampling rates (fs) ---
        readonly double fsDepth = 10.0;
        readonly double fsAccel = 100.0;
        readonly double fsTemp = 1.0;
        readonly double fsVibra = 200.0;
        readonly double fsPres = 1.0;

        // CATATAN PENTING: Variabel Chart (chartTimeDepth, chartFreqDepth, dst) TIDAK dideklarasikan di sini.
        // Mereka dideklarasikan secara otomatis di file Form1.Designer.cs.

        // Konstanta untuk durasi simulasi (Durasi yang cukup untuk melihat sinyal/frekuensi)
        const double DURATION_DEPTH = 20.0;
        const double DURATION_ACCEL = 2.0;
        const double DURATION_TEMP = 2000.0;
        const double DURATION_VIBRA = 5.0;
        const double DURATION_PRES = 4000.0;

        public Form1()
        {
            // InitializeComponent() memanggil kode dari Form1.Designer.cs yang mendeklarasikan semua Chart
            InitializeComponent();

            ResetSimulation(); // Panggil Reset saat startup untuk memastikan chart kosong
        }

        // ----------------- Utility: ensure series exists -----------------
        private void EnsureSeries(Chart chart, string seriesName, SeriesChartType type = SeriesChartType.Line)
        {
            // Semua nama chart seperti 'chartTimeDepth' diakses langsung dari Form1.Designer.cs
            if (chart == null) return;
            if (chart.Series.IndexOf(seriesName) == -1)
            {
                var s = new Series(seriesName) { ChartType = type, BorderWidth = 2 };
                chart.Series.Add(s);
            }
        }

        // ----------------- Time-domain generators (dari PDF) -----------------
        private List<double> GenerateSnowDepth(double D0, double durationSec)
        {
            var outp = new List<double>();
            double f = 0.05;
            double dt = 1.0 / fsDepth;
            for (double t = 0; t < durationSec; t += dt)
                outp.Add(D0 + 50.0 * Math.Sin(2 * Math.PI * f * t));
            return outp;
        }

        private List<double> GenerateAccel(double bias, double durationSec)
        {
            var outp = new List<double>();
            double f = 10.0;
            double dt = 1.0 / fsAccel;
            for (double t = 0; t < durationSec; t += dt)
                outp.Add(bias + 300.0 * Math.Sin(2 * Math.PI * f * t));
            return outp;
        }

        private List<double> GenerateTemperature(double T0, double durationSec)
        {
            var outp = new List<double>();
            double f = 0.001;
            double dt = 1.0 / fsTemp;
            for (double t = 0; t < durationSec; t += dt)
                outp.Add(T0 + 0.5 * Math.Sin(2 * Math.PI * f * t));
            return outp;
        }

        private List<double> GenerateVibration(double A, double f, double durationSec)
        {
            var outp = new List<double>();
            double dt = 1.0 / fsVibra;
            for (double t = 0; t < durationSec; t += dt)
                outp.Add(200.0 + A * Math.Sin(2 * Math.PI * f * t));
            return outp;
        }

        private List<double> GeneratePressure(double P0, double durationSec)
        {
            var outp = new List<double>();
            double f = 0.0003;
            double dt = 1.0 / fsPres;
            for (double t = 0; t < durationSec; t += dt)
                outp.Add(P0 + 0.5 * Math.Sin(2 * Math.PI * f * t));
            return outp;
        }

        // ----------------- Fill time chart -----------------
        private void FillTimeChart(Chart chart, string seriesName, List<double> data, double fs)
        {
            if (chart == null) return;
            EnsureSeries(chart, seriesName, SeriesChartType.Line);
            var s = chart.Series[seriesName];
            s.Points.Clear();
            for (int i = 0; i < data.Count; i++)
            {
                double t = i / fs;
                s.Points.AddXY(t, data[i]);
            }
            chart.ChartAreas[0].RecalculateAxesScale();
        }

        // ----------------- FFT compute & plot -----------------
        private (List<double> freqs, List<double> mags) ComputeFFTAndPlot(List<double> timeData, Chart chartFreq, string freqSeriesName, double fs)
        {
            var freqs = new List<double>();
            var mags = new List<double>();
            if (chartFreq == null) return (freqs, mags);

            int N_original = timeData.Count;
            int N = 1;
            while (N < N_original) N <<= 1;

            EnsureSeries(chartFreq, freqSeriesName, SeriesChartType.Column);
            var s = chartFreq.Series[freqSeriesName];
            s.Points.Clear();
            s.ChartType = SeriesChartType.Column;

            if (N_original < 2) return (freqs, mags);

            Complex[] buf = new Complex[N];
            for (int i = 0; i < N; i++)
            {
                buf[i] = (i < N_original) ? new Complex(timeData[i], 0) : new Complex(0, 0);
            }

            Fourier.Forward(buf, FourierOptions.Matlab);

            int half = N / 2;
            for (int k = 0; k < half; k++)
            {
                double freq = k * fs / N;
                double mag = buf[k].Magnitude;
                freqs.Add(freq);
                mags.Add(mag);
                s.Points.AddXY(freq, mag);
            }
            chartFreq.ChartAreas[0].RecalculateAxesScale();
            return (freqs, mags);
        }

        // ===========================================================
        // ======================= S - DOMAIN ========================
        // ===========================================================

        private double ComputeSDomain(List<double> data, double fs)
        {
            if (data == null || data.Count == 0) return 0.0;
            double sum = 0.0;
            double dt = 1.0 / fs;
            for (int n = 0; n < data.Count; n++)
            {
                double t = n * dt;
                sum += data[n] * Math.Exp(-1.0 * t) * dt;
            }
            return sum;
        }

        private void PlotSDomain(string label, double value)
        {
            if (chartSDomain == null) return;
            EnsureSeries(chartSDomain, "SDomain", SeriesChartType.Point);
            var s = chartSDomain.Series["SDomain"];

            for (int i = s.Points.Count - 1; i >= 0; i--)
            {
                if (s.Points[i].AxisLabel == label)
                {
                    s.Points.RemoveAt(i);
                }
            }
            s.Points.AddXY(label, value);
            chartSDomain.ChartAreas[0].RecalculateAxesScale();
        }

        // ===========================================================
        // ======================= Z - DOMAIN ========================
        // ===========================================================

        private double ComputeZDomain(List<double> data)
        {
            if (data == null || data.Count == 0) return 0.0;
            return data.Sum();
        }

        private void PlotZDomain(string label, double value)
        {
            if (chartZDomain == null) return;
            EnsureSeries(chartZDomain, "ZDomain", SeriesChartType.Point);
            var s = chartZDomain.Series["ZDomain"];

            for (int i = s.Points.Count - 1; i >= 0; i--)
            {
                if (s.Points[i].AxisLabel == label)
                {
                    s.Points.RemoveAt(i);
                }
            }
            s.Points.AddXY(label, value);
            chartZDomain.ChartAreas[0].RecalculateAxesScale();
        }

        // ----------------- Tombol RESET -----------------
        private void ClearChartSeries(Chart chart, string seriesName = null)
        {
            if (chart == null) return;
            if (seriesName != null && chart.Series.IndexOf(seriesName) != -1)
            {
                chart.Series[seriesName].Points.Clear();
            }
            else
            {
                chart.Series.Clear();
            }
        }

        private void ResetSimulation()
        {
            // Reset Buffers
            depthData.Clear(); tempData.Clear(); presData.Clear(); vibraData.Clear();
            acceX.Clear(); acceY.Clear(); acceZ.Clear();

            // Clear Time Domain Charts
            ClearChartSeries(chartTimeDepth);
            ClearChartSeries(chartTimeAcce);
            ClearChartSeries(chartTimeTemp);
            ClearChartSeries(chartTimeVibra);
            ClearChartSeries(chartTimePres);

            // Clear Frequency Domain Charts
            ClearChartSeries(chartFreqDepth);
            ClearChartSeries(chartFreqAcce);
            ClearChartSeries(chartFreqTemp);
            ClearChartSeries(chartFreqVibra);
            ClearChartSeries(chartFreqPres);

            // Clear S and Z Domain Charts 
            ClearChartSeries(chartSDomain, "SDomain");
            ClearChartSeries(chartZDomain, "ZDomain");

            // Re-ensure Series for S/Z Domain (Point Type)
            EnsureSeries(chartSDomain, "SDomain", SeriesChartType.Point);
            EnsureSeries(chartZDomain, "ZDomain", SeriesChartType.Point);
        }

        // EVENT HANDLER UNTUK TOMBOL RESET
        private void btnReset_Click(object sender, EventArgs e)
        {
            ResetSimulation();
        }

        // ----------------- BUTTON HANDLERS -----------------

        // Snow Depth
        private void btnSnowDone_Click(object sender, EventArgs e)
        {
            if (!double.TryParse(txtSnow.Text, out double D0)) { MessageBox.Show("Masukkan angka Depth (D0) yang benar."); return; }

            depthData = GenerateSnowDepth(D0, DURATION_DEPTH);
            FillTimeChart(chartTimeDepth, "Depth", depthData, fsDepth);
            ComputeFFTAndPlot(depthData, chartFreqDepth, "DepthFFT", fsDepth);

            double S_depth = ComputeSDomain(depthData, fsDepth);
            PlotSDomain("Depth", S_depth);

            double Z_depth = ComputeZDomain(depthData);
            PlotZDomain("Depth", Z_depth);
        }

        // Temperature
        private void btnTempDone_Click(object sender, EventArgs e)
        {
            if (!double.TryParse(txtTemp.Text, out double T0)) { MessageBox.Show("Masukkan angka Temperature (T0) yang benar."); return; }

            tempData = GenerateTemperature(T0, DURATION_TEMP);
            FillTimeChart(chartTimeTemp, "Temperature", tempData, fsTemp);
            ComputeFFTAndPlot(tempData, chartFreqTemp, "TempFFT", fsTemp);

            double S_temp = ComputeSDomain(tempData, fsTemp);
            PlotSDomain("Temp", S_temp);

            double Z_temp = ComputeZDomain(tempData);
            PlotZDomain("Temp", Z_temp);
        }

        // Pressure
        private void btnPresDone_Click(object sender, EventArgs e)
        {
            if (!double.TryParse(txtPres.Text, out double P0)) { MessageBox.Show("Masukkan angka Pressure (P0) yang benar."); return; }

            presData = GeneratePressure(P0, DURATION_PRES);
            FillTimeChart(chartTimePres, "Pressure", presData, fsPres);
            ComputeFFTAndPlot(presData, chartFreqPres, "PresFFT", fsPres);

            double S_pres = ComputeSDomain(presData, fsPres);
            PlotSDomain("Pres", S_pres);

            double Z_pres = ComputeZDomain(presData);
            PlotZDomain("Pres", Z_pres);
        }

        // Vibration
        private void btnAmpDone_Click(object sender, EventArgs e)
        {
            if (!double.TryParse(txtAmp.Text, out double A)) { MessageBox.Show("Masukkan angka Amplitude yang benar."); return; }
            if (!double.TryParse(txtFreq.Text, out double f)) { MessageBox.Show("Masukkan angka Frequency yang benar."); return; }

            vibraData = GenerateVibration(A, f, DURATION_VIBRA);
            FillTimeChart(chartTimeVibra, "Amplitude", vibraData, fsVibra);
            ComputeFFTAndPlot(vibraData, chartFreqVibra, "VibraFFT", fsVibra);

            double S_vib = ComputeSDomain(vibraData, fsVibra);
            PlotSDomain("Vibra", S_vib);

            double Z_vib = ComputeZDomain(vibraData);
            PlotZDomain("Vibra", Z_vib);
        }

        private void btnFreqDone_Click(object sender, EventArgs e)
        {
            btnAmpDone_Click(sender, e);
        }

        // Accelerometer (Helper untuk hitung S/Z domain dari Magnitudo)
        private void ProcessAccelerometerData()
        {
            // Perhitungan S/Z Domain dilakukan berdasarkan Magnitudo (akar kuadrat dari (x^2 + y^2 + z^2))
            if (acceX.Count > 0 && acceY.Count > 0 && acceZ.Count > 0)
            {
                List<double> accMag = new List<double>();
                int n = Math.Min(acceX.Count, Math.Min(acceY.Count, acceZ.Count));
                for (int i = 0; i < n; i++)
                {
                    double m = Math.Sqrt(acceX[i] * acceX[i] + acceY[i] * acceY[i] + acceZ[i] * acceZ[i]);
                    accMag.Add(m);
                }

                double S_acc = ComputeSDomain(accMag, fsAccel);
                PlotSDomain("Acce", S_acc);

                double Z_acc = ComputeZDomain(accMag);
                PlotZDomain("Acce", Z_acc);
            }

            // Memastikan semua sensor ditampilkan di S/Z Domain (walaupun nilainya 0 jika data kosong)
            if (depthData.Count == 0) PlotSDomain("Depth", 0.0);
            if (tempData.Count == 0) PlotSDomain("Temp", 0.0);
            if (presData.Count == 0) PlotSDomain("Pres", 0.0);
            if (vibraData.Count == 0) PlotSDomain("Vibra", 0.0);

            if (depthData.Count == 0) PlotZDomain("Depth", 0.0);
            if (tempData.Count == 0) PlotZDomain("Temp", 0.0);
            if (presData.Count == 0) PlotZDomain("Pres", 0.0);
            if (vibraData.Count == 0) PlotZDomain("Vibra", 0.0);
        }

        private void btnAcceXDone_Click(object sender, EventArgs e)
        {
            if (!double.TryParse(txtAcceX.Text, out double ax0)) { MessageBox.Show("Masukkan angka Accel X yang benar."); return; }
            acceX = GenerateAccel(ax0, DURATION_ACCEL);
            FillTimeChart(chartTimeAcce, "x", acceX, fsAccel);
            ComputeFFTAndPlot(acceX, chartFreqAcce, "AcceXFFT", fsAccel);

            if (acceY.Count > 0) FillTimeChart(chartTimeAcce, "y", acceY, fsAccel);
            if (acceZ.Count > 0) FillTimeChart(chartTimeAcce, "z", acceZ, fsAccel);

            ProcessAccelerometerData();
        }

        private void btnAcceYDone_Click(object sender, EventArgs e)
        {
            if (!double.TryParse(txtAcceY.Text, out double ay0)) { MessageBox.Show("Masukkan angka Accel Y yang benar."); return; }
            acceY = GenerateAccel(ay0, DURATION_ACCEL);
            FillTimeChart(chartTimeAcce, "y", acceY, fsAccel);
            ComputeFFTAndPlot(acceY, chartFreqAcce, "AcceYFFT", fsAccel);

            if (acceX.Count > 0) FillTimeChart(chartTimeAcce, "x", acceX, fsAccel);
            if (acceZ.Count > 0) FillTimeChart(chartTimeAcce, "z", acceZ, fsAccel);

            ProcessAccelerometerData();
        }

        private void btnAcceZDone_Click(object sender, EventArgs e)
        {
            if (!double.TryParse(txtAcceZ.Text, out double az0)) { MessageBox.Show("Masukkan angka Accel Z yang benar."); return; }
            acceZ = GenerateAccel(az0, DURATION_ACCEL);
            FillTimeChart(chartTimeAcce, "z", acceZ, fsAccel);
            ComputeFFTAndPlot(acceZ, chartFreqAcce, "AcceZFFT", fsAccel);

            if (acceX.Count > 0) FillTimeChart(chartTimeAcce, "x", acceX, fsAccel);
            if (acceY.Count > 0) FillTimeChart(chartTimeAcce, "y", acceY, fsAccel);

            ProcessAccelerometerData();
        }

        // ----------------- Designer referenced empty handlers (safe no-op) -----------------
        private void Form1_Load(object sender, EventArgs e) { }
        private void label6_Click(object sender, EventArgs e) { }
        private void label10_Click(object sender, EventArgs e) { }
        private void label12_Click(object sender, EventArgs e) { }
        private void chart1_Click(object sender, EventArgs e) { }
    }
}