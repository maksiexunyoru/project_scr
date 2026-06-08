from selenium import webdriver
from selenium.webdriver.common.by import By
from selenium.webdriver.support.ui import WebDriverWait
from selenium.webdriver.support import expected_conditions as EC

geckodriver_path = '/share/work/wanghj/biosoft/firefox/geckodriver'

driver = webdriver.Firefox(executable_path=geckodriver_path)

share_url = "https://cosbrowser.cloud.tencent.com/share/?id=M2Wbh5t9NaX6V3qfZ025d1tf&token=yKaVxJSb3dOc%2BoHGMXd4cVyqGZoTYaL2Ec159QTNiwACNUrbhuNAAdfXCRj7f93C"
driver.get(share_url)








download_link = driver.execute_script("return document.querySelector('div[data-action=\"download\"]').getAttribute('data-link');")



