import re
import sys

def process_fasta(input_file, output_file):
    # 中文正则匹配模式（包含全角符号）
    chinese_pattern = re.compile(r'[\u4e00-\u9fa5\uff01-\uffef]')
    
    with open(input_file, 'r', encoding='utf-8') as infile, \
         open(output_file, 'w', encoding='utf-8') as outfile:
        
        for line in infile:
            # 处理标题行（以>开头的行）
            if line.startswith('>'):
                # 去除>符号
                title = line[1:].strip()
                # 移除所有中文字符
                cleaned_title = chinese_pattern.sub('', title)
                # 去除多余空格（连续空格转为单个空格）
                cleaned_title = re.sub(r'\s+', ' ', cleaned_title).strip()
                # 重新添加>符号并写入
                outfile.write(f'>{cleaned_title}\n')
            else:
                # 非标题行直接写入（序列部分不处理）
                outfile.write(line)

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("用法: python remove_chinese_from_fasta.py <输入FASTA文件> <输出FASTA文件>")
        sys.exit(1)
    
    input_path = sys.argv[1]
    output_path = sys.argv[2]
    process_fasta(input_path, output_path)
    print(f"处理完成！结果已保存至 {output_path}")
