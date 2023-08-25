python compare_md5.py /path/to/file1.txt /path/to/file2.txt


python get_md5.py /path/to/input_directory /path/to/output_file.txt


g++ -std=c++17 -o md5_verify md5_verify.cpp -pthread


md5_verify_md5 ./DATA7  24 > w.o 2>&1 &


# 我有一个文件夹，里面有很多级文件夹，我想要递归读取这个文件夹里面的md5文件并使用md5sum -c 命令计算该文件夹中文件的md5值，这个文件以.txt结尾，格式是这样的：
# 49223f34ac142c815237968eac39ad09  S20-1_FRAS19H100711-1r_1.clean.fq.gz
# 7e11706b19d4943f05baa0484b072cbc  S20-1_FRAS19H100711-1r_2.clean.fq.gz
# 注意，第二列是文件名且不带路径，请用c++实现,对了，还要加一个线程数的参数




md5_verify -i ./ -o ./errors.txt -t 36 > w.o 2>&1 &



我有一批样本文件夹，如X_CK_2，里面有样本，名字是这样的X_CK_2_1.fastq.gz，X_CK_2_2.fastq.gz，我想批量把这批样本名字中的_改成-，当然_2，_1这个不改,怎么操作


01.RawData/6-2/6-2_2.fq.gz: