/* ============================================================
   STFT — Short-Time Fourier Transform
   Chirp/multi-sine signal + windowed FFT + spectrogram
   ============================================================ */
window.SPZoo = window.SPZoo || {};
window.SPZoo.itemData = (function () {
    'use strict';

    var params = {
        N: 512,
        fs: 512,
        signalType: 'chirp',  /* 'chirp' or 'multi' */
        freq1: 5,
        freq2: 100,
        amp1: 1.0,
        amp2: 0.6,
        windowSize: 64,
        hopSize: 16,
        windowType: 'hann'
    };

    var config = {
        width: 800,
        height: 560,
        accentColor: '#58a6ff',
        timeDomainX: [0, 1],
        timeDomainY: [-1.5, 1.5],
        freqDomainX: [0, 256],
        freqDomainY: [0, 1],
        timeXLabel: 'Time (s)',
        timeYLabel: 'Amplitude',
        freqXLabel: 'Frequency (Hz)',
        freqYLabel: 'Magnitude'
    };

    function generateSignal(p) {
        p = p || params;
        var N = p.N;
        var fs = p.fs;
        var samples = new Array(N);

        if (p.signalType === 'chirp') {
            /* Linear chirp from freq1 to freq2 */
            var f0 = p.freq1;
            var f1 = p.freq2;
            var T = N / fs;
            var k = (f1 - f0) / T;
            for (var n = 0; n < N; n++) {
                var t = n / fs;
                samples[n] = p.amp1 * Math.sin(2 * Math.PI * (f0 * t + 0.5 * k * t * t));
            }
        } else {
            /* Multi-sine */
            for (var n = 0; n < N; n++) {
                var t = n / fs;
                samples[n] = p.amp1 * Math.sin(2 * Math.PI * p.freq1 * t)
                           + p.amp2 * Math.sin(2 * Math.PI * p.freq2 * t);
            }
        }
        return samples;
    }

    /* Window functions */
    function getWindow(M, type) {
        type = type || 'hann';
        var w = new Array(M);
        for (var n = 0; n < M; n++) {
            switch (type) {
                case 'rectangular':
                    w[n] = 1;
                    break;
                case 'hann':
                    w[n] = 0.5 * (1 - Math.cos(2 * Math.PI * n / (M - 1)));
                    break;
                case 'hamming':
                    w[n] = 0.54 - 0.46 * Math.cos(2 * Math.PI * n / (M - 1));
                    break;
                case 'blackman':
                    w[n] = 0.42 - 0.5 * Math.cos(2 * Math.PI * n / (M - 1))
                         + 0.08 * Math.cos(4 * Math.PI * n / (M - 1));
                    break;
                default:
                    w[n] = 0.5 * (1 - Math.cos(2 * Math.PI * n / (M - 1)));
            }
        }
        return w;
    }

    /* Simple radix-2 FFT for STFT frames */
    function fft(real, imag) {
        var N = real.length;
        if (N <= 1) return;
        if (N & (N - 1)) return; /* must be power of 2 */

        /* Bit-reversal */
        var logN = Math.round(Math.log2(N));
        for (var i = 0; i < N; i++) {
            var j = 0;
            for (var b = 0; b < logN; b++) {
                j = (j << 1) | ((i >> b) & 1);
            }
            if (j > i) {
                var tmp = real[i]; real[i] = real[j]; real[j] = tmp;
                tmp = imag[i]; imag[i] = imag[j]; imag[j] = tmp;
            }
        }

        for (var s = 1; s <= logN; s++) {
            var m = 1 << s;
            var halfM = m >> 1;
            var wR = Math.cos(-2 * Math.PI / m);
            var wI = Math.sin(-2 * Math.PI / m);
            for (var k = 0; k < N; k += m) {
                var tR = 1, tI = 0;
                for (var j = 0; j < halfM; j++) {
                    var uR = tR * real[k + j + halfM] - tI * imag[k + j + halfM];
                    var uI = tR * imag[k + j + halfM] + tI * real[k + j + halfM];
                    real[k + j + halfM] = real[k + j] - uR;
                    imag[k + j + halfM] = imag[k + j] - uI;
                    real[k + j] += uR;
                    imag[k + j] += uI;
                    var tmp = tR * wR - tI * wI;
                    tI = tR * wI + tI * wR;
                    tR = tmp;
                }
            }
        }
    }

    /* Zero-pad to next power of 2 */
    function nextPow2(n) {
        var p = 1;
        while (p < n) p <<= 1;
        return p;
    }

    /* Compute STFT — returns 2D array [frame][bin] of magnitudes */
    function computeSTFT(samples, p) {
        p = p || params;
        var winSize = p.windowSize;
        var hop = p.hopSize;
        var win = getWindow(winSize, p.windowType);
        var fftSize = nextPow2(winSize);
        var halfBins = fftSize / 2;
        var frames = [];

        for (var start = 0; start + winSize <= samples.length; start += hop) {
            var real = new Array(fftSize);
            var imag = new Array(fftSize);
            for (var i = 0; i < fftSize; i++) {
                real[i] = (i < winSize) ? samples[start + i] * win[i] : 0;
                imag[i] = 0;
            }
            fft(real, imag);

            var mag = new Array(halfBins);
            for (var k = 0; k < halfBins; k++) {
                mag[k] = Math.sqrt(real[k] * real[k] + imag[k] * imag[k]) / fftSize;
            }
            frames.push(mag);
        }
        return frames;
    }

    return {
        config: config,
        params: params,
        generateSignal: generateSignal,
        getWindow: getWindow,
        computeSTFT: computeSTFT
    };
})();
