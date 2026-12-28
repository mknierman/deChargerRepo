using NUnit.Framework;
using SignalProcessing;

namespace Science.Tests
{
    [TestFixture]
    public class AxisRangeTests
    {
        [Test]
        public void TryNormalizeOrdersReversedBounds()
        {
            double start, end;
            Assert.That(AxisRange.TryNormalize(12.5, 3.25, out start, out end), Is.True);
            Assert.That(start, Is.EqualTo(3.25));
            Assert.That(end, Is.EqualTo(12.5));
        }

        [Test]
        public void TryNormalizeRejectsNaNAndInfinity()
        {
            double start, end;
            Assert.That(AxisRange.TryNormalize(double.NaN, 1, out start, out end), Is.False);
            Assert.That(AxisRange.TryNormalize(1, double.PositiveInfinity, out start, out end), Is.False);
        }

        [Test]
        public void HasWidthRejectsZeroAndTinySpansIncludingReversed()
        {
            Assert.That(AxisRange.HasWidth(5, 5), Is.False);
            Assert.That(AxisRange.HasWidth(5.00001, 5), Is.False);
            Assert.That(AxisRange.HasWidth(5, 5.1), Is.True);
            Assert.That(AxisRange.HasWidth(5.1, 5), Is.True);
        }

        [Test]
        public void PixelsSelectedUsesVisibleViewWidthAndZeroWhenViewIsEmpty()
        {
            var pixels = AxisRange.PixelsSelected(10, 12, 0, 10, 200);
            Assert.That(pixels, Is.EqualTo(40).Within(1e-9));

            Assert.That(AxisRange.PixelsSelected(10, 12, 4, 4, 200), Is.EqualTo(0));
            Assert.That(AxisRange.PixelsSelected(10, 12, 0, 10, 0), Is.EqualTo(0));
        }

        [Test]
        public void ClickVsDragUsesPixelTolerance()
        {
            Assert.That(AxisRange.IsClick(5.9, 6), Is.True);
            Assert.That(AxisRange.IsClick(6.0, 6), Is.False);
        }

        [Test]
        public void GetMaxYValueForXRangeAcceptsReversedAndOutOfRangeBounds()
        {
            var points = new PointSet();
            points.Add(1.0, 10f);
            points.Add(2.0, 40f);
            points.Add(3.0, 25f);
            points.Add(4.0, 15f);

            Assert.That(points.GetMaxYValueForXRange(1.5, 3.5), Is.EqualTo(40));
            Assert.That(points.GetMaxYValueForXRange(3.5, 1.5), Is.EqualTo(40));
            Assert.That(points.GetMaxYValueForXRange(-10, 10), Is.EqualTo(40));
            Assert.That(points.GetMaxYValueForXRange(2.0, 2.0), Is.EqualTo(40));
        }

        [Test]
        public void GetMaxYValueForXRangeReturnsNullWhenNoPointsExist()
        {
            var empty = new PointSet();
            Assert.That(empty.GetMaxYValueForXRange(0, 1), Is.Null);
            Assert.That(empty.GetMaxYValueForXRange(1, 0), Is.Null);
        }
    }
}
