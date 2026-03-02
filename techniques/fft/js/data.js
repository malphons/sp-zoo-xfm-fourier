/* ============================================================
   FFT — Fast Fourier Transform (Radix-2 Cooley-Tukey)
   Signal generation + O(N log N) FFT computation
   ============================================================ */
window.SPZoo = window.SPZoo || {};
window.SPZoo.itemData = (function () {
    'use strict';

    var params = {
        N: 256,
        fs: 256,
        freq1: 10,
        amp1: 1.0,
        freq2: 25,
        amp2: 0.7,
        freq3: 50,
        amp3: 0.3,
        noiseLevel: 0
    };

    var config = {
        width: 800,
        height: 560,
        accentColor: '#58a6ff',
        timeDomainX: [0, 1],
        timeDomainY: [-2.5, 2.5],
        freqDomainX: [0, 128],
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
        for (var n = 0; n < N; n++) {
            var t = n / fs;
            samples[n] = p.amp1 * Math.sin(2 * Math.PI * p.freq1 * t)
                       + p.amp2 * Math.sin(2 * Math.PI * p.freq2 * t)
                       + p.amp3 * Math.sin(2 * Math.PI * p.freq3 * t);
            if (p.noiseLevel > 0) {
                samples[n] += p.noiseLevel * (Math.random() * 2 - 1);
            }
        }
        return samples;
    }

    /* Bit-reversal permutation */
    function bitReverse(x, numBits) {
        var result = 0;
        for (var i = 0; i < numBits; i++) {
            result = (result << 1) | (x & 1);
            x >>= 1;
        }
        return result;
    }

    /* Radix-2 Cooley-Tukey FFT (iterative, in-place) */
    function computeFFT(samples) {
        var N = samples.length;
        var logN = Math.round(Math.log2(N));
        var opCount = 0;

        /* Bit-reversal copy */
        var real = new Array(N);
        var imag = new Array(N);
        for (var i = 0; i < N; i++) {
            var j = bitReverse(i, logN);
            real[j] = samples[i];
            imag[j] = 0;
        }

        /* Butterfly stages */
        for (var s = 1; s <= logN; s++) {
            var m = 1 << s;          /* sub-DFT size */
            var halfM = m >> 1;
            var wReal = Math.cos(-2 * Math.PI / m);
            var wImag = Math.sin(-2 * Math.PI / m);

            for (var k = 0; k < N; k += m) {
                var twReal = 1, twImag = 0;
                for (var j = 0; j < halfM; j++) {
                    var tReal = twReal * real[k + j + halfM] - twImag * imag[k + j + halfM];
                    var tImag = twReal * imag[k + j + halfM] + twImag * real[k + j + halfM];

                    real[k + j + halfM] = real[k + j] - tReal;
                    imag[k + j + halfM] = imag[k + j] - tImag;
                    real[k + j] += tReal;
                    imag[k + j] += tImag;

                    var tmp = twReal * wReal - twImag * wImag;
                    twImag = twReal * wImag + twImag * wReal;
                    twReal = tmp;
                    opCount++;
                }
            }
        }

        var magnitude = new Array(N);
        var phase = new Array(N);
        for (var i = 0; i < N; i++) {
            magnitude[i] = Math.sqrt(real[i] * real[i] + imag[i] * imag[i]) / N;
            phase[i] = Math.atan2(imag[i], real[i]);
        }

        return { magnitude: magnitude, phase: phase, real: real, imag: imag, ops: opCount };
    }

    function getHalfSpectrum(result) {
        var half = Math.floor(result.magnitude.length / 2);
        return {
            magnitude: result.magnitude.slice(0, half),
            phase: result.phase.slice(0, half)
        };
    }

    function normalizeMag(mag) {
        var max = 0;
        for (var i = 0; i < mag.length; i++) {
            if (mag[i] > max) max = mag[i];
        }
        if (max === 0) return mag;
        return mag.map(function (v) { return v / max; });
    }

    /* Complexity comparison */
    function complexityComparison(N) {
        return {
            dft: N * N,
            fft: Math.round(N * Math.log2(N)),
            speedup: (N * N) / Math.round(N * Math.log2(N))
        };
    }

    return {
        config: config,
        params: params,
        generateSignal: generateSignal,
        computeFFT: computeFFT,
        getHalfSpectrum: getHalfSpectrum,
        normalizeMag: normalizeMag,
        complexityComparison: complexityComparison
    };
})();
