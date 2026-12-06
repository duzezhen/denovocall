from setuptools import Distribution, setup


class DenovocallDistribution(Distribution):
    # setuptools' editable wheel checks has_data() before installing data files.
    has_data = Distribution.has_data_files


setup(distclass=DenovocallDistribution)
