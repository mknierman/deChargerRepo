//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//    http://www.apache.org/licenses/LICENSE-2.0
//-----------------------------------------------------------------------

using System;

namespace SignalProcessing
{
    /// <summary>
    /// Axis range and chromatogram selection math used by TIC zoom / click hit-testing.
    /// </summary>
    public static class AxisRange
    {
        public const double DefaultMinWidth = 0.0001;

        /// <summary>
        /// Orders two axis values so start is less than or equal to end. Rejects NaN/Infinity.
        /// </summary>
        public static bool TryNormalize(double a, double b, out double start, out double end)
        {
            start = 0;
            end = 0;

            if (double.IsNaN(a) || double.IsNaN(b) || double.IsInfinity(a) || double.IsInfinity(b))
                return false;

            start = Math.Min(a, b);
            end = Math.Max(a, b);
            return true;
        }

        /// <summary>
        /// True when the normalized span is wide enough to treat as a zoom or range drag.
        /// </summary>
        public static bool HasWidth(double start, double end, double minWidth = DefaultMinWidth)
        {
            double normalizedStart, normalizedEnd;
            if (!TryNormalize(start, end, out normalizedStart, out normalizedEnd))
                return false;

            return (normalizedEnd - normalizedStart) >= minWidth;
        }

        /// <summary>
        /// Pixel width of a drag, using the currently visible axis span.
        /// Returns 0 when the view or axis has no usable width.
        /// </summary>
        public static double PixelsSelected(double startValue, double endValue, double viewMin, double viewMax, double axisWidth)
        {
            if (double.IsNaN(startValue) || double.IsNaN(endValue) || double.IsNaN(viewMin) || double.IsNaN(viewMax) || double.IsNaN(axisWidth))
                return 0;

            if (axisWidth <= 0)
                return 0;

            double viewStart, viewEnd;
            if (!TryNormalize(viewMin, viewMax, out viewStart, out viewEnd))
                return 0;

            var viewWidth = viewEnd - viewStart;
            if (viewWidth <= 0)
                return 0;

            return Math.Abs(endValue - startValue) * (axisWidth / viewWidth);
        }

        public static bool IsClick(double pixelsSelected, double pixelTolerance)
        {
            return pixelsSelected < pixelTolerance;
        }
    }
}
