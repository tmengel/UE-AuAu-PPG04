#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent25()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.9058,227.8704,3638.466);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_nwindows_cent25_fx1106[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent25_fy1106[8] = { 1528.32, 1451.52, 2634.229, 2250.206, 1820.111, 1390.028, 1021.375, 360.9363 };
   Double_t g_nwindows_cent25_fex1106[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent25_fey1106[8] = { 0, 0, 0.002783866, 0.0085522, 0.01303942, 0.01451656, 0.01714749, 0.006676003 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent25_fx1106,g_nwindows_cent25_fy1106,g_nwindows_cent25_fex1106,g_nwindows_cent25_fey1106);
   gre->SetName("g_nwindows_cent25");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent251106 = new TH1F("Graph_g_nwindows_cent251106","Graph",100,0,185.8);
   Graph_g_nwindows_cent251106->SetMinimum(1);
   Graph_g_nwindows_cent251106->SetMaximum(3424.497);
   Graph_g_nwindows_cent251106->SetDirectory(nullptr);
   Graph_g_nwindows_cent251106->SetStats(0);
   Graph_g_nwindows_cent251106->SetLineWidth(2);
   Graph_g_nwindows_cent251106->SetMarkerStyle(20);
   Graph_g_nwindows_cent251106->SetMarkerSize(1.2);
   Graph_g_nwindows_cent251106->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent251106->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent251106->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent251106->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent251106->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent251106->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent251106->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent251106->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent251106->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent251106->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent251106->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent251106->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent251106->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent251106->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent251106->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent251106->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent251106->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent251106->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent251106->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent251106->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent251106);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.55,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.75,"50-52%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
