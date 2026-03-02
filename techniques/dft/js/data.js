/* ============================================================
   DFT — Discrete Fourier Transform
   Signal generation + naive O(N^2) DFT computation
   ============================================================ */
window.SPZoo = window.SPZoo || {};
window.SPZoo.itemData = (function () {
    'use strict';

    var params = {
        N: 128,
        fs: 128,
        freq1: 5,
        amp1: 1.0,
        freq2: 12,
        amp2: 0.5,
        noiseLevel: 0
    };

    var config = {
        width: 800,
        height: 560,
        accentColor: '#58a6ff',
        timeDomainX: [0, 1],
        timeDomainY: [-2, 2],
        freqDomainX: [0, 64],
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
                       + p.amp2 * Math.sin(2 * Math.PI * p.freq2 * t);
            if (p.noiseLevel > 0) {
                samples[n] += p.noiseLevel * (Math.random() * 2 - 1);
            }
        }
        return samples;
    }

    function computeDFT(samples) {
        var N = samples.length;
        var real = new Array(N);
        var imag = new Array(N);
        for (var k = 0; k < N; k++) {
            real[k] = 0;
            imag[k] = 0;
            for (var n = 0; n < N; n++) {
                var angle = -2 * Math.PI * k * n / N;
                real[k] += samples[n] * Math.cos(angle);
                imag[k] += samples[n] * Math.sin(angle);
            }
        }
        var magnitude = new Array(N);
        var phase = new Array(N);
        for (var k = 0; k < N; k++) {
            magnitude[k] = Math.sqrt(real[k] * real[k] + imag[k] * imag[k]) / N;
            phase[k] = Math.atan2(imag[k], real[k]);
        }
        return { magnitude: magnitude, phase: phase, real: real, imag: imag };
    }

    function getHalfSpectrum(result) {
        var half = Math.floor(result.magnitude.length / 2);
        return {
            magnitude: result.magnitude.slice(0, half),
            phase: result.phase.slice(0, half)
        };
    }

    /* Normalize magnitude so max = 1 */
    function normalizeMag(mag) {
        var max = 0;
        for (var i = 0; i < mag.length; i++) {
            if (mag[i] > max) max = mag[i];
        }
        if (max === 0) return mag;
        return mag.map(function (v) { return v / max; });
    }

    return {
        config: config,
        params: params,
        generateSignal: generateSignal,
        computeDFT: computeDFT,
        getHalfSpectrum: getHalfSpectrum,
        normalizeMag: normalizeMag
    };
})();
