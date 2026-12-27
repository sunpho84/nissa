#!/bin/bash -e

# bison: at least 3.6, needed by the custom syntax errors of the parser
wget http://ftp.gnu.org/gnu/bison/bison-3.8.2.tar.gz -O -|tar xzvf -
cd bison*
./configure --prefix=$HOME
make -j 8
make install
cd ..
rm -fr bison*

#flex
git clone https://github.com/westes/flex.git
cd flex*
./autogen.sh
./configure --prefix=$HOME
make -j8
make install
cd ..
rm -fr flex*
