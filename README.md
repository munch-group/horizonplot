# horizonplot

A Python package for creating horizon plots - a space-efficient visualization technique for displaying large time-series or sequential data with both positive and negative values.

## What are Horizon Plots?

Horizon plots are a data visualization technique that allows you to visualize many time series in a compact space. They work by dividing the data into bands and layering them on top of each other, making it possible to display dozens or even hundreds of series in a single view while still being able to identify patterns and outliers.

## Installation

Install using conda:

```bash
conda install -c kaspermunch horizonplot
```

or using pip:

```bash
pip install horizonplot
```

## Requirements

- Python >= 3.6
- pandas >= 1.0
- numpy >= 1.1
- seaborn >= 0.1
- matplotlib >= 3.0

## Quick Start

```python
from horizonplot import horizonplot
import pandas as pd
import numpy as np

# Create sample data
n = 1500
pops = 50

df = pd.DataFrame({
    'chrom': ['chr1'] * pops * n,
    'pop': [x for y in ([chr(65+i)] * n for i in range(pops)) for x in y],
    'start': list(range(n)) * pops,
    'pi': list(np.sin(np.linspace(-np.pi, 10*np.pi, n))) * pops
})

# Create horizon plot
fig = horizonplot(df, 'pi', width=1, col='chrom', row='pop',
                  size=0.3, aspect=100)
```

## Parameters

- `df`: pandas DataFrame containing the data
- `key`: column name containing the values to plot
- `width`: width of each data point
- `cut`: threshold for dividing the data into bands (optional)
- `quantile_span`: tuple (e.g., (0.05, 0.95)) for automatic cut calculation (optional)
- `start`: column name for x-axis positions (default: 'start')
- `col`: column name for faceting by columns (default: 'chrom')
- `row`: column name for faceting by rows (default: 'pop')
- `beginzero`: whether to start x-axis at zero (default: False)
- `pop_sorting`: custom sorting order for rows (optional)
- `size`: height of each facet (default: 0.5)
- `aspect`: aspect ratio of facets (default: 40)
- `colors`: list of colors for the bands (optional)

## Examples

See the [example.ipynb](example.ipynb) notebook for detailed examples including:
- Simple sine wave visualizations
- Noisy data with Gaussian noise
- Multiple populations and chromosomes

## Author

Kasper Munch

## Links

- GitHub: https://github.com/kaspermunch/horizonplot
- PyPI: https://pypi.org/project/horizonplot/

