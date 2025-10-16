// The contents of ESP_fft.h
/*
  ESP32 FFT
  =========
  This provides a vanilla radix-2 FFT implementation and a test example.
  Author
  ------
  This code was written by [Robin Scheibler](http://www.robinscheibler.org) during rainy days in October 2017.

  "Classified" for ESP and Arduino by M. Steltman May 2021

  License
  -------
  Copyright (c) 2017 Robin Scheibler
  Permission is hereby granted, free of charge, to any person obtaining a copy
  of this software and associated documentation files (the "Software"), to deal
  in the Software without restriction, including without limitation the rights
  to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
  copies of the Software, and to permit persons to whom the Software is
  furnished to do so, subject to the following conditions:
  The above copyright notice and this permission notice shall be included in all
  copies or substantial portions of the Software.
  THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
  IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
  FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
  AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
  LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
  OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
  SOFTWARE.
*/
#pragma once

typedef enum
{
  FFT_REAL,
  FFT_COMPLEX
} fft_type_t;

typedef enum
{
  FFT_FORWARD,
  FFT_BACKWARD
} fft_direction_t;

#ifndef TWO_PI
#define TWO_PI 6.28318530
#endif

#define FFT_OWN_INPUT_MEM 1
#define FFT_OWN_OUTPUT_MEM 2
#define USE_SPLIT_RADIX 1
#define LARGE_BASE_CASE 1

class ESP_fft {

public:
  ESP_fft(int size, int samplefreq,fft_type_t type, fft_direction_t direction, float input[], float output[]);
  ~ESP_fft();

  void  hammingWindow();
  void  removeDC();
  void  execute();
  void  complexToMagnitude();
  float majorPeak()       {return _max_mag ;}
  float majorPeakFreq()   {return _fundamental_freq ;}
  float binWidth()        {return _binwidth; }
  float frequency(int i)  {return i * _binwidth; }

private:
  int             _size;          // FFT size
  int             _samplefreq;
  fft_type_t      _type;          // real or complex
  fft_direction_t _direction;     // forward or backward
  float        *  _input;         // pointer to input buffer
  float        *  _output;        // pointer to output buffer
  float        *  _twiddle_factors;  // pointer to buffer holding twiddle factors
  float           _binwidth;      // freq per bin
  unsigned int    _flags;         // FFT flags
  float           _max_mag = 0;
  float           _fundamental_freq = 0;

private:
  // workers
  void fft();
  void ifft();
  void rfft();
  void irfft();
  // helpers
  void fft_primitive(float *x, float *y, int n, int stride, int tw_stride);
  void ifft_primitive(float *x, float *y,int n, int stride, int tw_stride);
  void split_radix_fft(float *x, float *y, int n, int stride, int tw_stride);
  void fft8(float *input,int stride_in, float *output, int stride_out);
  void fft4(float *input,int stride_in, float *output,int stride_out);

};

// The contents of ESP_fft.cpp
/*
  ESP FFT
  =========
  This provides a vanilla radix-2 FFT implementation and a test example.
  Author
  ------
  This code was written by [Robin Scheibler](http://www.robinscheibler.org) during rainy days in October 2017.

 "Classified" for ESP and ARduino by M. Steltman May 2021

  License
  -------
  Copyright (c) 2017 Robin Scheibler , 2021 Michiel Steltman

  The MIT license

*/
#include <Arduino.h>

/*
 * Constructor Prepare an FFT of correct size and types.
 *
 * If no input or output buffers are provided, they will be allocated.
 */
ESP_fft::ESP_fft(int size, int samplefreq,fft_type_t type, fft_direction_t direction, float input[], float output[]) :
  _size(size), _samplefreq(samplefreq), _type(type),_direction(direction),_input(input),_output(output)  {

  // Check if the size is a power of two
  if ((size & (size-1)) != 0) {  // tests if size is a power of two
    log_e("fftsize must be a power of two");
    return;
  }
  _binwidth = (float)_samplefreq/_size;

  // start configuration
  _flags = 0;

  // Allocate and precompute twiddle factors
  _twiddle_factors = new float[2 * _size];

//   If malloc failed a constructing an instace there is something seriously wrong.
//   Hence: abort(), pointless to continue
//
  if ( _twiddle_factors == NULL) {
    log_e("Out of memory");
    return;
  }

  // init twiddle
  float two_pi_by_n = TWO_PI / _size;

  for (int k = 0, m = 0 ; k < _size ; k++, m+=2)
  {
    _twiddle_factors[m] = cosf(two_pi_by_n * k);    // real
    _twiddle_factors[m+1] = sinf(two_pi_by_n * k);  // imag
  }
}

// release memory
ESP_fft::~ESP_fft()
{
  delete[] _twiddle_factors;
}

void ESP_fft::complexToMagnitude() {

  _max_mag=0;
  _fundamental_freq = 0;
  for (int k = 1 ; k < _size/ 2 ; k++)
  {
    /*The real part of a magnitude at a frequency is followed by the corresponding imaginary part in the output*/
    float mag = sqrt(pow(_output[2*k],2) + pow(_output[2*k+1],2))/1;
    float freq = frequency(k);
//    sprintf(print_buf,"%f Hz : %f", freq, mag);
//    Serial.println(print_buf);
    if(mag > _max_mag)
    {
        _max_mag = mag;
        _fundamental_freq = freq;
    }
    _output[k] = mag;
  }
}

// Remove DC by removing any signal offeset from average
//
void ESP_fft::removeDC() {
  float avg = 0;
  for (int k = 1 ; k < _size ; k++) {
    avg += _input[k];
  }
  avg/= _size;
  for (int k = 1 ; k < _size; k++) {
    _input[k] -= avg;
  }
}

// Hamming, copied from Arduino FFT
//
void ESP_fft::hammingWindow() {

  float samplesMinusOne = (float(_size) - 1.0);
  for (uint16_t i = 0; i < (_size >> 1); i++) {
    float indexMinusOne = float(i);
    float ratio = (indexMinusOne / samplesMinusOne);
    float weighingFactor = 0.54 - (0.46 * cos(TWO_PI * ratio));
    _input[i] *= weighingFactor;
    _input[_size - (i + 1)] *= weighingFactor;
  }
}

// execute
//
void ESP_fft::execute()
{

  if (_type == FFT_REAL) {
      if (_direction == FFT_FORWARD)
        rfft();
      else
      if (_direction == FFT_BACKWARD)
        irfft();
  } else if (_type == FFT_COMPLEX) {
      if (_direction == FFT_FORWARD)
        fft();
      else
      if (_direction == FFT_BACKWARD)
        ifft();
    }
}

//
// Private helpers, unmodified from c
// not necessary to pass parameters
void ESP_fft::fft()
{
  /*
   * Forward fast Fourier transform
   * DIT, radix-2, out-of-place implementation
   *
   * Parameters
   * ----------
   *  input (float *)
   *    The input array containing the complex samples with
   *    real/imaginary parts interleaved [Re(x0), Im(x0), ..., Re(x_n-1), Im(x_n-1)]
   *  output (float *)
   *    The output array containing the complex samples with
   *    real/imaginary parts interleaved [Re(x0), Im(x0), ..., Re(x_n-1), Im(x_n-1)]
   *  n (int)
   *    The FFT size, should be a power of 2
   */

#if USE_SPLIT_RADIX
  split_radix_fft(_input, _output, _size, 2, 2);
#else
  fft_primitive(_input, _output, _size, 2, 2);
#endif
}

void ESP_fft::ifft()
{
  /*
   * Inverse fast Fourier transform
   * DIT, radix-2, out-of-place implementation
   *
   * Parameters
   * ----------
   *  input (float *)
   *    The input array containing the complex samples with
   *    real/imaginary parts interleaved [Re(x0), Im(x0), ..., Re(x_n-1), Im(x_n-1)]
   *  output (float *)
   *    The output array containing the complex samples with
   *    real/imaginary parts interleaved [Re(x0), Im(x0), ..., Re(x_n-1), Im(x_n-1)]
   *  n (int)
   *    The FFT size, should be a power of 2
   */
  ifft_primitive(_input, _output, _size, 2, 2);
}

void ESP_fft::rfft()
{

  float *x = _input;
  float *y = _output;
  int n = _size;

// This code uses the two-for-the-price-of-one strategy
#if USE_SPLIT_RADIX
  split_radix_fft(x, y, n / 2, 2, 4);
#else
  fft_primitive  (x, y, n / 2, 2, 4);
#endif

  // Now apply post processing to recover positive
  // frequencies of the real FFT
  float t = y[0];
  y[0] = t + y[1];  // DC coefficient
  y[1] = t - y[1];  // Center coefficient

  // Apply post processing to quarter element
  // this boils down to taking complex conjugate
  y[n/2+1] = -y[n/2+1];

  // Now process all the other frequencies
  int k;
  for (k = 2 ; k < n / 2 ; k += 2)
  {
    float xer, xei, x0r, xoi, c, s, tr, ti;

    c = _twiddle_factors[k];
    s = _twiddle_factors[k+1];

    // even half coefficient
    xer = 0.5 * (y[k] + y[n-k]);
    xei = 0.5 * (y[k+1] - y[n-k+1]);

    // odd half coefficient
    x0r = 0.5 * (y[k+1] + y[n-k+1]);
    xoi = - 0.5 * (y[k] - y[n-k]);

    tr =  c * x0r + s * xoi;
    ti = -s * x0r + c * xoi;

    y[k]   = xer + tr;
    y[k+1] = xei + ti;

    y[n-k]   =   xer - tr;
    y[n-k+1] = -(xei - ti);
  }
}

void ESP_fft::irfft()
{
  /*
   * Destroys content of input vector
   */
  int k;
  float *x = _input;
  float *y = _output;
  int n = _size;

  // Here we need to apply a pre-processing first
  float t = x[0];
  x[0] = 0.5 * (t + x[1]);
  x[1] = 0.5 * (t - x[1]);

  x[n/2+1] = -x[n/2+1];

  for (k = 2 ; k < n / 2 ; k += 2)
  {
    float xer, xei, x0r, xoi, c, s, tr, ti;

    c = _twiddle_factors[k];
    s = _twiddle_factors[k+1];

    xer = 0.5 * (x[k] + x[n-k]);
    tr  = 0.5 * (x[k] - x[n-k]);

    xei = 0.5 * (x[k+1] - x[n-k+1]);
    ti  = 0.5 * (x[k+1] + x[n-k+1]);

    x0r = c * tr - s * ti;
    xoi = s * tr + c * ti;

    x[k]   = xer - xoi;
    x[k+1] = x0r + xei;

    x[n-k]   = xer + xoi;
    x[n-k+1] = x0r - xei;
  }

  ifft_primitive(x, y, n / 2, 2,4);
}

void ESP_fft::fft_primitive(float *x, float *y, int n, int stride,int tw_stride)
{
  /*
   * This code will compute the FFT of the input vector x
   *
   * The input data is assumed to be real/imag interleaved
   *
   * The size n should be a power of two
   *
   * y is an output buffer of size 2n to accomodate for complex numbers
   *
   * Forward fast Fourier transform
   * DIT, radix-2, out-of-place implementation
   *
   * For a complex FFT, call first stage as:
   * fft(x, y, n, 2, 2);
   *
   * Parameters
   * ----------
   *  x (float *)
   *    The input array containing the complex samples with
   *    real/imaginary parts interleaved [Re(x0), Im(x0), ..., Re(x_n-1), Im(x_n-1)]
   *  y (float *)
   *    The output array containing the complex samples with
   *    real/imaginary parts interleaved [Re(x0), Im(x0), ..., Re(x_n-1), Im(x_n-1)]
   *  n (int)
   *    The FFT size, should be a power of 2
   *  stride (int)
   *    The number of elements to skip between two successive samples
   *  tw_stride (int)
   *    The number of elements to skip between two successive twiddle factors
   */
  int k;
  float t;

#if LARGE_BASE_CASE
  // End condition, stop at n=8 to avoid one trivial recursion
  if (n == 8)
  {
    fft8(x, stride, y, 2);
    return;
  }
#else
  // End condition, stop at n=2 to avoid one trivial recursion
  if (n == 2)
  {
    y[0] = x[0] + x[stride];
    y[1] = x[1] + x[stride + 1];
    y[2] = x[0] - x[stride];
    y[3] = x[1] - x[stride + 1];
    return;
  }
#endif

  // Recursion -- Decimation In Time algorithm
  fft_primitive(x, y, n / 2, 2 * stride,  2 * tw_stride);             // even half
  fft_primitive(x + stride, y+n, n / 2, 2 * stride, 2 * tw_stride);  // odd half

  // Stitch back together

  // We can a few multiplications in the first step
  t = y[0];
  y[0] = t + y[n];
  y[n] = t - y[n];

  t = y[1];
  y[1] = t + y[n+1];
  y[n+1] = t - y[n+1];

  for (k = 1 ; k < n / 2 ; k++)
  {
    float x1r, x1i, x2r, x2i, c, s;
    c = _twiddle_factors[k * tw_stride];
    s = _twiddle_factors[k * tw_stride + 1];

    x1r = y[2 * k];
    x1i = y[2 * k + 1];
    x2r =  c * y[n + 2 * k] + s * y[n + 2 * k + 1];
    x2i = -s * y[n + 2 * k] + c * y[n + 2 * k + 1];

    y[2 * k] = x1r + x2r;
    y[2 * k + 1] = x1i + x2i;

    y[n + 2 * k] = x1r - x2r;
    y[n + 2 * k + 1] = x1i - x2i;
  }
}

void ESP_fft::split_radix_fft(float *x, float *y, int n, int stride,int tw_stride)
{
  /*
   * This code will compute the FFT of the input vector x
   *
   * The input data is assumed to be real/imag interleaved
   *
   * The size n should be a power of two
   *
   * y is an output buffer of size 2n to accomodate for complex numbers
   *
   * Forward fast Fourier transform
   * Split-Radix
   * DIT, radix-2, out-of-place implementation
   *
   * For a complex FFT, call first stage as:
   * fft(x, y, n, 2, 2);
   *
   * Parameters
   * ----------
   *  x (float *)
   *    The input array containing the complex samples with
   *    real/imaginary parts interleaved [Re(x0), Im(x0), ..., Re(x_n-1), Im(x_n-1)]
   *  y (float *)
   *    The output array containing the complex samples with
   *    real/imaginary parts interleaved [Re(x0), Im(x0), ..., Re(x_n-1), Im(x_n-1)]
   *  n (int)
   *    The FFT size, should be a power of 2
   *  stride (int)
   *    The number of elements to skip between two successive samples
   *  _twiddle_factors (float *)
   *    The array of twiddle factors
   *  tw_stride (int)
   *    The number of elements to skip between two successive twiddle factors
   */
  int k;

#if LARGE_BASE_CASE
  // End condition, stop at n=2 to avoid one trivial recursion
  if (n == 8)
  {
    fft8(x, stride, y, 2);
    return;
  }
  else if (n == 4)
  {
    fft4(x, stride, y, 2);
    return;
  }
#else
  // End condition, stop at n=2 to avoid one trivial recursion
  if (n == 2)
  {
    y[0] = x[0] + x[stride];
    y[1] = x[1] + x[stride + 1];
    y[2] = x[0] - x[stride];
    y[3] = x[1] - x[stride + 1];
    return;
  }
  else if (n == 1)
  {
    y[0] = x[0];
    y[1] = x[1];
    return;
  }
#endif

  // Recursion -- Decimation In Time algorithm
  split_radix_fft(x, y, n / 2, 2 * stride, 2 * tw_stride);
  split_radix_fft(x + stride, y + n, n / 4, 4 * stride, 4 * tw_stride);
  split_radix_fft(x + 3 * stride, y + n + n / 2, n / 4, 4 * stride, 4 * tw_stride);

  // Stitch together the output
  float u1r, u1i, u2r, u2i, x1r, x1i, x2r, x2i;
  float t;

  // We can save a few multiplications in the first step
  u1r = y[0];
  u1i = y[1];
  u2r = y[n / 2];
  u2i = y[n / 2 + 1];

  x1r = y[n];
  x1i = y[n + 1];
  x2r = y[n / 2 + n];
  x2i = y[n / 2 + n + 1];

  t = x1r + x2r;
  y[0] = u1r + t;
  y[n]     = u1r - t;

  t = x1i + x2i;
  y[1] = u1i + t;
  y[n + 1] = u1i - t;

  t = x2i - x1i;
  y[n / 2]     = u2r - t;
  y[n + n / 2]     = u2r + t;

  t = x1r - x2r;
  y[n / 2 + 1] = u2i - t;
  y[n + n / 2 + 1] = u2i + t;

  for (k = 1 ; k < n / 4 ; k++)
  {
    float u1r, u1i, u2r, u2i, x1r, x1i, x2r, x2i, c1, s1, c2, s2;
    c1 = _twiddle_factors[k * tw_stride];
    s1 = _twiddle_factors[k * tw_stride + 1];
    c2 = _twiddle_factors[3 * k * tw_stride];
    s2 = _twiddle_factors[3 * k * tw_stride + 1];

    u1r = y[2 * k];
    u1i = y[2 * k + 1];
    u2r = y[2 * k + n / 2];
    u2i = y[2 * k + n / 2 + 1];

    x1r =  c1 * y[n + 2 * k] + s1 * y[n + 2 * k + 1];
    x1i = -s1 * y[n + 2 * k] + c1 * y[n + 2 * k + 1];
    x2r =  c2 * y[n / 2 + n + 2 * k] + s2 * y[n / 2 + n + 2 * k + 1];
    x2i = -s2 * y[n / 2 + n + 2 * k] + c2 * y[n / 2 + n + 2 * k + 1];

    t = x1r + x2r;
    y[2 * k]     = u1r + t;
    y[2 * k + n]     = u1r - t;

    t = x1i + x2i;
    y[2 * k + 1] = u1i + t;
    y[2 * k + n + 1] = u1i - t;

    t = x2i - x1i;
    y[2 * k + n / 2]     = u2r - t;
    y[2 * k + n + n / 2]     = u2r + t;

    t = x1r - x2r;
    y[2 * k + n / 2 + 1] = u2i - t;
    y[2 * k + n + n / 2 + 1] = u2i + t;
  }

}

void ESP_fft::ifft_primitive(float *x, float *y, int n, int stride, int tw_stride)
{

#if USE_SPLIT_RADIX
  split_radix_fft(x, y, n, stride, tw_stride);
#else
  fft_primitive(x, y, n, stride, tw_stride);
#endif

  int ks;

  int ns = n * stride;

  // reverse all coefficients from 1 to n / 2 - 1
  for (ks = stride ; ks < ns / 2 ; ks += stride)
  {
    float t;

    t = y[ks];
    y[ks] = y[ns-ks];
    y[ns-ks] = t;

    t = y[ks+1];
    y[ks+1] = y[ns-ks+1];
    y[ns-ks+1] = t;
  }

  // Apply normalization
  float norm = 1. / n;
  for (ks = 0 ; ks < ns ; ks += stride)
  {
    y[ks]   *= norm;
    y[ks+1] *= norm;
  }

}
// in class, so default is inlined
//
void ESP_fft::fft8(float *input, int stride_in, float *output, int stride_out)
{
  /*
   * Unrolled implementation of FFT8 for a little more performance
   */
  float a0r, a1r, a2r, a3r, a4r, a5r, a6r, a7r;
  float a0i, a1i, a2i, a3i, a4i, a5i, a6i, a7i;
  float b0r, b1r, b2r, b3r, b4r, b5r, b6r, b7r;
  float b0i, b1i, b2i, b3i, b4i, b5i, b6i, b7i;
  float t;
  float sin_pi_4 = 0.7071067812;

  a0r = input[0];
  a0i = input[1];
  a1r = input[stride_in];
  a1i = input[stride_in+1];
  a2r = input[2*stride_in];
  a2i = input[2*stride_in+1];
  a3r = input[3*stride_in];
  a3i = input[3*stride_in+1];
  a4r = input[4*stride_in];
  a4i = input[4*stride_in+1];
  a5r = input[5*stride_in];
  a5i = input[5*stride_in+1];
  a6r = input[6*stride_in];
  a6i = input[6*stride_in+1];
  a7r = input[7*stride_in];
  a7i = input[7*stride_in+1];

  // Stage 1

  b0r = a0r + a4r;
  b0i = a0i + a4i;

  b1r = a1r + a5r;
  b1i = a1i + a5i;

  b2r = a2r + a6r;
  b2i = a2i + a6i;

  b3r = a3r + a7r;
  b3i = a3i + a7i;

  b4r = a0r - a4r;
  b4i = a0i - a4i;

  b5r = a1r - a5r;
  b5i = a1i - a5i;
  // W_8^1 = 1/sqrt(2) - j / sqrt(2)
  t = b5r + b5i;
  b5i = (b5i - b5r) * sin_pi_4;
  b5r = t * sin_pi_4;

  // W_8^2 = -j
  b6r = a2i - a6i;
  b6i = a6r - a2r;

  b7r = a3r - a7r;
  b7i = a3i - a7i;
  // W_8^3 = -1 / sqrt(2) + j / sqrt(2)
  t = sin_pi_4 * (b7i - b7r);
  b7i = - (b7r + b7i) * sin_pi_4;
  b7r = t;

  // Stage 2

  a0r = b0r + b2r;
  a0i = b0i + b2i;

  a1r = b1r + b3r;
  a1i = b1i + b3i;

  a2r = b0r - b2r;
  a2i = b0i - b2i;

  // * j
  a3r = b1i - b3i;
  a3i = b3r - b1r;

  a4r = b4r + b6r;
  a4i = b4i + b6i;

  a5r = b5r + b7r;
  a5i = b5i + b7i;

  a6r = b4r - b6r;
  a6i = b4i - b6i;

  // * j
  a7r = b5i - b7i;
  a7i = b7r - b5r;

  // Stage 3

  // X[0]
  output[0] = a0r + a1r;
  output[1] = a0i + a1i;

  // X[4]
  output[4*stride_out] = a0r - a1r;
  output[4*stride_out+1] = a0i - a1i;

  // X[2]
  output[2*stride_out] = a2r + a3r;
  output[2*stride_out+1] = a2i + a3i;

  // X[6]
  output[6*stride_out] = a2r - a3r;
  output[6*stride_out+1] = a2i - a3i;

  // X[1]
  output[stride_out] = a4r + a5r;
  output[stride_out+1] = a4i + a5i;

  // X[5]
  output[5*stride_out] = a4r - a5r;
  output[5*stride_out+1] = a4i - a5i;

  // X[3]
  output[3*stride_out] = a6r + a7r;
  output[3*stride_out+1] = a6i + a7i;

  // X[7]
  output[7*stride_out] = a6r - a7r;
  output[7*stride_out+1] = a6i - a7i;

}

void ESP_fft::fft4(float *input, int stride_in, float *output, int stride_out)
{
  /*
   * Unrolled implementation of FFT4 for a little more performance
   */
  float t1, t2;

  t1 = input[0] + input[2*stride_in];
  t2 = input[stride_in] + input[3*stride_in];
  output[0] = t1 + t2;
  output[2*stride_out] = t1 - t2;

  t1 = input[1] + input[2*stride_in+1];
  t2 = input[stride_in+1] + input[3*stride_in+1];
  output[1] = t1 + t2;
  output[2*stride_out+1] = t1 - t2;

  t1 = input[0] - input[2*stride_in];
  t2 = input[stride_in+1] - input[3*stride_in+1];
  output[stride_out] = t1 + t2;
  output[3*stride_out] = t1 - t2;

  t1 = input[1] - input[2*stride_in+1];
  t2 = input[3*stride_in] - input[stride_in];
  output[stride_out+1] = t1 + t2;
  output[3*stride_out+1] = t1 - t2;
}

// The contents of TimeDecoder.h
#ifndef TIMEDECODER_H
#define TIMEDECODER_H

#include <Arduino.h>

#define FFT_N 2048 // FFT size
#define SAMPLE_FREQ 8000 // Sampling frequency

class TimeDecoder {
public:
  enum Station { UNKNOWN, WWV, CHU, AUTO };
  TimeDecoder();
  void processSample(int sample);
  bool timeAvailable();
  unsigned long getEpoch();
  void setStation(Station station);

private:
  void detectStation();
  void decodeWWV();
  void decodeCHU();

  float fft_input[FFT_N];
  float fft_output[FFT_N];
  ESP_fft *fft;

  int sample_count;
  Station currentStation;
  Station selectedStation;

  // WWV decoding variables
  int wwv_frame[60];
  int wwv_bit_count;
  unsigned long last_bit_time;

  unsigned long decodedEpoch;
  bool isTimeDecoded;
};

#endif

// The contents of TimeDecoder.cpp
TimeDecoder::TimeDecoder() {
  fft = new ESP_fft(FFT_N, SAMPLE_FREQ, FFT_REAL, FFT_FORWARD, fft_input, fft_output);
  sample_count = 0;
  currentStation = UNKNOWN;
  selectedStation = AUTO;
  decodedEpoch = 0;
  isTimeDecoded = false;

  wwv_bit_count = 0;
  last_bit_time = 0;
  memset(wwv_frame, 0, sizeof(wwv_frame));
}

void TimeDecoder::setStation(Station station) {
  selectedStation = station;
}

void TimeDecoder::processSample(int sample) {
  if (sample_count < FFT_N) {
    fft_input[sample_count++] = sample;
  }

  if (sample_count == FFT_N) {
    if (selectedStation == AUTO) {
      detectStation();
    } else {
      currentStation = selectedStation;
    }

    if (currentStation == WWV) {
      decodeWWV();
    } else if (currentStation == CHU) {
      decodeCHU();
    }

    sample_count = 0; // Reset for next round
  }
}

void TimeDecoder::detectStation() {
  fft->execute();
  fft->complexToMagnitude();

  float wwv_magnitude = 0;
  float chu_magnitude = 0;

  // Average the magnitude around the target frequencies for more robust detection
  int wwv_bin = round(100 / fft->binWidth());
  for (int i = -2; i <= 2; i++) {
    wwv_magnitude += fft_output[wwv_bin + i];
  }

  int chu_bin1 = round(2025 / fft->binWidth());
  int chu_bin2 = round(2225 / fft->binWidth());
  for (int i = -2; i <= 2; i++) {
    chu_magnitude += fft_output[chu_bin1 + i];
    chu_magnitude += fft_output[chu_bin2 + i];
  }

  if (wwv_magnitude > chu_magnitude && wwv_magnitude > 5000) { // Increased threshold
    currentStation = WWV;
    Serial.println("Detected WWV");
  } else if (chu_magnitude > wwv_magnitude && chu_magnitude > 5000) {
    currentStation = CHU;
    Serial.println("Detected CHU");
  } else {
    currentStation = UNKNOWN;
  }
}

void TimeDecoder::decodeWWV() {
    // This function is a more detailed placeholder for decoding the WWV time signal.
    // A full, production-ready implementation would require advanced signal processing
    // and robust error handling to work reliably in noisy, real-world conditions.

    // 1. Analyze the 100 Hz Subcarrier Amplitude
    fft->execute();
    fft->complexToMagnitude();
    int wwv_bin = round(100 / fft->binWidth());
    float magnitude = fft_output[wwv_bin];

    // A more robust pulse detection would use a running average of the signal
    // energy to set a dynamic threshold, making it less sensitive to volume changes.
    // For this example, we'll continue with a simplified threshold logic.
    bool pulse = magnitude < 500; // This threshold is highly empirical and needs tuning.

    // 2. Measure Pulse Durations to Determine Bit Values
    if (pulse) {
        if (last_bit_time == 0) {
            last_bit_time = millis();
        }
    } else {
        if (last_bit_time > 0) {
            long pulse_duration = millis() - last_bit_time;
            int bit = -1; // -1 for unknown/error

            if (pulse_duration > 150 && pulse_duration < 300) {
                bit = 0; // A 200 ms pulse represents a binary 0.
            } else if (pulse_duration > 450 && pulse_duration < 600) {
                bit = 1; // A 500 ms pulse represents a binary 1.
            } else if (pulse_duration > 750 && pulse_duration < 900) {
                bit = 2; // An 800 ms pulse is a marker.
            }

            // 3. Frame Synchronization and BCD Decoding
            if (bit != -1) {
                if (wwv_bit_count < 60) {
                    wwv_frame[wwv_bit_count++] = bit;
                }

                // The WWV frame is synchronized by two consecutive marker pulses
                // at the end of one minute (second 59) and the start of the next (second 0).
                if (bit == 2 && wwv_frame[(wwv_bit_count + 58) % 60] == 2) { // Corrected index check
                    // Frame synchronized. Now, parse the BCD time code.

                    struct tm timeinfo;

                    // BCD parsing (simplified)
                    timeinfo.tm_min = (wwv_frame[1] * 1) + (wwv_frame[2] * 2) + (wwv_frame[3] * 4) + (wwv_frame[4] * 8) +
                                      (wwv_frame[6] * 10) + (wwv_frame[7] * 20) + (wwv_frame[8] * 40);

                    timeinfo.tm_hour = (wwv_frame[12] * 1) + (wwv_frame[13] * 2) + (wwv_frame[14] * 4) + (wwv_frame[15] * 8) +
                                       (wwv_frame[17] * 10) + (wwv_frame[18] * 20);

                    timeinfo.tm_yday = (wwv_frame[23] * 1) + (wwv_frame[24] * 2) + (wwv_frame[25] * 4) + (wwv_frame[26] * 8) +
                                       (wwv_frame[28] * 10) + (wwv_frame[29] * 20) + (wwv_frame[30] * 40) + (wwv_frame[31] * 80) +
                                       (wwv_frame[33] * 100) + (wwv_frame[34] * 200);

                    // Year information is also available, but requires more logic to combine with day of year.
                    // For now, we'll assume the current year.
                    time_t now;
                    time(&now);
                    struct tm *local_time = localtime(&now);
                    timeinfo.tm_year = local_time->tm_year;

                    // Convert to epoch
                    decodedEpoch = mktime(&timeinfo);
                    isTimeDecoded = true;

                    // Reset for the next frame
                    wwv_bit_count = 0;
                    memset(wwv_frame, 0, sizeof(wwv_frame));
                }
            }
            last_bit_time = 0;
        }
    }

    // A complete implementation would also need logic to handle frame timeouts
    // (e.g., if a full 60 bits aren't received within a reasonable period).
}

void TimeDecoder::decodeCHU() {
  // Placeholder for CHU decoding logic
}


bool TimeDecoder::timeAvailable() {
  if (isTimeDecoded) {
    isTimeDecoded = false;
    return true;
  }
  return false;
}

unsigned long TimeDecoder::getEpoch() {
  return decodedEpoch;
}


// The contents of the web files as string literals
const char index_html[] PROGMEM = R"rawliteral(
<!DOCTYPE html>
<html>
<head>
  <title>ESP32 Radio Time Sync</title>
  <link rel="stylesheet" type="text/css" href="style.css">
</head>
<body>
  <h1>ESP32 Radio Time Sync</h1>
  <div id="time-container">
    <p>Current Time: <span id="time"></span></p>
  </div>
  <div id="station-selector">
    <label for="station">Select Station:</label>
    <select id="station">
      <option value="auto">Auto</option>
      <option value="wwv">WWV</option>
      <option value="chu">CHU</option>
    </select>
  </div>
  <script src="script.js"></script>
</body>
</html>
)rawliteral";

const char style_css[] PROGMEM = R"rawliteral(
body {
  background-color: #fce4ec; /* Light pink */
  font-family: 'Georgia', serif;
  color: #333;
  text-align: center;
  padding-top: 50px;
}

h1 {
  color: #c2185b; /* Magenta */
  font-family: 'Playfair Display', serif;
}

#time-container, #station-selector {
  background-color: #fff;
  border: 1px solid #c2185b;
  border-radius: 10px;
  padding: 20px;
  margin: 20px auto;
  width: 300px;
  box-shadow: 0 2px 4px rgba(0,0,0,0.1);
}

#time {
  font-size: 1.5em;
  font-weight: bold;
  color: #c2185b;
}

label {
  margin-right: 10px;
}

select {
  padding: 5px;
  border-radius: 5px;
  border: 1px solid #c2185b;
}
)rawliteral";

const char script_js[] PROGMEM = R"rawliteral(
function updateTime() {
  fetch('/time')
    .then(response => response.text())
    .then(data => {
      document.getElementById('time').innerText = data;
    });
}

document.getElementById('station').addEventListener('change', function() {
  fetch('/station?station=' + this.value);
});

// Update the time every second
setInterval(updateTime, 1000);

// Initial time update
updateTime();
)rawliteral";


// The main sketch file
#include <Arduino.h>
#include <WiFi.h>
#include <WiFiUdp.h>
#include <ESPAsyncWebServer.h>

const char* ssid = "YOUR_SSID";
const char* password = "YOUR_PASSWORD";
IPAddress dns(192, 168, 1, 103);

AsyncWebServer server(80);
String station = "auto"; // Default station

// NTP Server variables
WiFiUDP udp;
const int NTP_PORT = 123;
const int NTP_PACKET_SIZE = 48;
byte ntpPacket[NTP_PACKET_SIZE];
unsigned long currentEpoch = 0; // Will be updated by the radio time signal

// ADC variables
#define ADC_PIN 1
#define CONVERSIONS_PER_PIN 1
#define SAMPLING_FREQ 8000
volatile bool adc_coversion_done = false;
adc_continuous_data_t* adc_result = NULL;
TimeDecoder timeDecoder;

void ARDUINO_ISR_ATTR adcComplete();
void handleNtpRequest();


void setup() {
  Serial.begin(115200);
  delay(1000);

  // Connect to WiFi
  WiFi.begin(ssid, password);
  while (WiFi.status() != WL_CONNECTED) {
    delay(1000);
    Serial.println("Connecting to WiFi...");
  }
  Serial.println("Connected to WiFi");

  // Set static DNS
  WiFi.config(INADDR_NONE, INADDR_NONE, INADDR_NONE, dns);

  Serial.print("IP address: ");
  Serial.println(WiFi.localIP());

  // Start NTP server
  udp.begin(NTP_PORT);
  Serial.println("NTP server started");

  // Setup ADC
  uint8_t adc_pins[] = {ADC_PIN};
  analogContinuous(adc_pins, 1, CONVERSIONS_PER_PIN, SAMPLING_FREQ, &adcComplete);
  analogContinuousStart();

  // Web server routes
  server.on("/", HTTP_GET, [](AsyncWebServerRequest *request){
    request->send_P(200, "text/html", index_html);
  });

  server.on("/style.css", HTTP_GET, [](AsyncWebServerRequest *request){
    request->send_P(200, "text/css", style_css);
  });

  server.on("/script.js", HTTP_GET, [](AsyncWebServerRequest *request){
    request->send_P(200, "text/javascript", script_js);
  });

  server.on("/time", HTTP_GET, [](AsyncWebServerRequest *request){
    // This will be updated with the actual time later
    struct tm timeinfo;
    time_t now = currentEpoch;
    gmtime_r(&now, &timeinfo);
    char timeString[20];
    strftime(timeString, sizeof(timeString), "%H:%M:%S", &timeinfo);
    request->send(200, "text/plain", timeString);
  });

  server.on("/station", HTTP_GET, [](AsyncWebServerRequest *request){
    if (request->hasParam("station")) {
      String stationStr = request->getParam("station")->value();
      if (stationStr == "auto") {
        timeDecoder.setStation(TimeDecoder::AUTO);
        Serial.println("Station set to: Auto");
      } else if (stationStr == "wwv") {
        timeDecoder.setStation(TimeDecoder::WWV);
        Serial.println("Station set to: WWV");
      } else if (stationStr == "chu") {
        timeDecoder.setStation(TimeDecoder::CHU);
        Serial.println("Station set to: CHU");
      }
    }
    request->send(200);
  });

  // Start server
  server.begin();
}

void loop() {
  handleNtpRequest();

  if (adc_coversion_done) {
    adc_coversion_done = false;
    if (analogContinuousRead(&adc_result, 0)) {
      timeDecoder.processSample(adc_result[0].avg_read_raw);
      if (timeDecoder.timeAvailable()) {
        currentEpoch = timeDecoder.getEpoch();
      }
    }
  }
}

void ARDUINO_ISR_ATTR adcComplete() {
  adc_coversion_done = true;
}

void handleNtpRequest() {
  int packetSize = udp.parsePacket();
  if (packetSize) {
    Serial.println("Received NTP request");
    udp.read(ntpPacket, NTP_PACKET_SIZE);

    // Set the response fields
    ntpPacket[1] = 1; // Stratum 1 (a primary reference clock)
    ntpPacket[2] = 6; // Poll Interval
    ntpPacket[3] = 0xEC; // Peer Clock Precision

    // Timestamps
    unsigned long highWord, lowWord;

    // Transmit Timestamp
    highWord = (currentEpoch + 2208988800UL) / 0x100000000ULL;
    lowWord = (currentEpoch + 2208988800UL) % 0x100000000ULL;
    ntpPacket[40] = (byte)(highWord >> 24);
    ntpPacket[41] = (byte)(highWord >> 16);
    ntpPacket[42] = (byte)(highWord >> 8);
    ntpPacket[43] = (byte)(highWord);
    ntpPacket[44] = (byte)(lowWord >> 24);
    ntpPacket[45] = (byte)(lowWord >> 16);
    ntpPacket[46] = (byte)(lowWord >> 8);
    ntpPacket[47] = (byte)(lowWord);

    // Send the response
    udp.beginPacket(udp.remoteIP(), udp.remotePort());
    udp.write(ntpPacket, NTP_PACKET_SIZE);
    udp.endPacket();
  }
}
