#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent20()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.9007,227.8704,3638.437);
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
   
   Double_t g_nwindows_cent20_fx1101[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent20_fy1101[8] = { 1528.32, 1451.52, 2634.208, 2250.143, 1820.02, 1389.933, 1021.253, 360.8929 };
   Double_t g_nwindows_cent20_fex1101[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent20_fey1101[8] = { 0, 0, 0.004733351, 0.01442152, 0.02200596, 0.02585856, 0.03051452, 0.01237143 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent20_fx1101,g_nwindows_cent20_fy1101,g_nwindows_cent20_fex1101,g_nwindows_cent20_fey1101);
   gre->SetName("g_nwindows_cent20");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent201101 = new TH1F("Graph_g_nwindows_cent201101","Graph",100,0,185.8);
   Graph_g_nwindows_cent201101->SetMinimum(1);
   Graph_g_nwindows_cent201101->SetMaximum(3424.47);
   Graph_g_nwindows_cent201101->SetDirectory(nullptr);
   Graph_g_nwindows_cent201101->SetStats(0);
   Graph_g_nwindows_cent201101->SetLineWidth(2);
   Graph_g_nwindows_cent201101->SetMarkerStyle(20);
   Graph_g_nwindows_cent201101->SetMarkerSize(1.2);
   Graph_g_nwindows_cent201101->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent201101->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent201101->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent201101->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent201101->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent201101->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent201101->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent201101->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent201101->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent201101->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent201101->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent201101->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent201101->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent201101->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent201101->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent201101->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent201101->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent201101->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent201101->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent201101->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent201101);
   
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
      tex = new TLatex(0.55,0.75,"40-42%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
