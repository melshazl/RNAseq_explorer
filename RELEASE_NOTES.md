# Release 1.0.1

- Radial exports retain the original Higher/Lower legend inside the circle.
  Its swatches and labels follow the final bar colors and names. No separate
  legend is added to a radial figure.
- Existing view and export caches are refreshed when the release changes;
  uploaded tables are retained within the current session.
- Settings-download buttons and separate settings files in plot ZIPs have
  been removed. Figure and underlying CSV downloads remain available.
- Release checksums accept Git's CRLF/LF conversions for text files and
  continue to check binary files byte for byte.
- Both full ZIP packages are built from the same source release and exclude
  uploads, private QA output, Python caches and virtual environments.

Python 3.12 remains the supported version. Licensing remains pending
institutional review; no open-source license has been assigned.
